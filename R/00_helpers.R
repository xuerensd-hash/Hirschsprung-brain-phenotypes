## Shared modules used across the pipeline: allele reconciliation, build
## reconciliation, linkage-disequilibrium proxy search and gene symbol
## reconciliation against the expression reference.

suppressMessages({library(data.table)})


## ---- reading summary statistics --------------------------------------------

## Every input is read through one function and returned in a common schema:
##   rsid, chr, pos, ea, oa, eaf, beta, se, pval, n
## Native column names, effect scales and readers are defined in
## inst/datasets.csv.
read_gwas <- function(m) {
  stopifnot(nrow(m) == 1L)
  f <- file.path(DIR_GWAS, m$file)
  if (!file.exists(f)) stop("Input not found: ", f)

  if (m$reader == "ieu_vcf") {
    if (!requireNamespace("VariantAnnotation", quietly = TRUE))
      stop("VariantAnnotation is required to read ", m$file)
    v  <- VariantAnnotation::readVcf(f, genome = m$build)
    gr <- SummarizedExperiment::rowRanges(v)
    g  <- VariantAnnotation::geno(v)
    d  <- data.table(
      rsid = names(gr),
      chr  = as.character(GenomicRanges::seqnames(gr)),
      pos  = GenomicRanges::start(gr),
      ea   = as.character(unlist(VariantAnnotation::alt(v))),
      oa   = as.character(VariantAnnotation::ref(v)),
      eaf  = if ("AF" %in% names(g)) as.numeric(g$AF[, 1]) else NA_real_,
      beta = as.numeric(g$ES[, 1]),
      se   = as.numeric(g$SE[, 1]),
      pval = 10^(-as.numeric(g$LP[, 1])),
      n    = if ("SS" %in% names(g)) as.integer(g$SS[, 1]) else NA_integer_)
  } else {
    if (m$reader == "zip") {
      inner <- utils::unzip(f, list = TRUE)
      inner <- inner[!grepl("^__MACOSX", inner$Name), ]
      main  <- inner$Name[which.max(inner$Length)]
      td    <- tempdir()
      utils::unzip(f, files = main, exdir = td, junkpaths = TRUE)
      raw <- fread(file.path(td, basename(main)))
    } else {
      raw <- fread(f, header = TRUE, sep = "auto")
    }
    setnames(raw, sub("^#", "", names(raw)))

    ## The FinnGen releases give a comma-separated identifier list; the first
    ## entry is used.
    if (m$reader == "finngen")
      raw[[m$col_snp]] <- sub(",.*$", "", raw[[m$col_snp]])

    need <- c(m$col_snp, m$col_chr, m$col_pos, m$col_ea, m$col_oa,
              m$col_effect, m$col_se, m$col_pval)
    absent <- setdiff(need, names(raw))
    if (length(absent))
      stop(m$dataset, ": column(s) not found in ", m$file, ": ",
           paste(absent, collapse = ", "))

    ## Some PGC releases report A1 frequency separately in cases (FRQ_A_*)
    ## and controls (FRQ_U_*). For those files, use the sample-size-weighted
    ## frequency rather than the case frequency alone. Nca and Nco vary by
    ## variant and are therefore taken from the file when available.
    eaf <- if (nzchar(m$col_eaf) && m$col_eaf %in% names(raw)) {
      as.numeric(raw[[m$col_eaf]])
    } else {
      rep(NA_real_, nrow(raw))
    }
    if (isTRUE(grepl("^FRQ_A_", m$col_eaf)) &&
        all(c("Nca", "Nco") %in% names(raw))) {
      frq_u <- grep("^FRQ_U_", names(raw), value = TRUE)
      if (length(frq_u) != 1L)
        stop(m$dataset, ": expected one FRQ_U_* column, found ", length(frq_u))
      nca <- as.numeric(raw[["Nca"]])
      nco <- as.numeric(raw[["Nco"]])
      den <- nca + nco
      eaf <- (eaf * nca + as.numeric(raw[[frq_u]]) * nco) / den
      eaf[!is.finite(den) | den <= 0] <- NA_real_
    }
    eaf[!is.finite(eaf) | eaf <= 0 | eaf >= 1] <- NA_real_

    d <- data.table(
      rsid = as.character(raw[[m$col_snp]]),
      chr  = as.character(raw[[m$col_chr]]),
      pos  = as.integer(raw[[m$col_pos]]),
      ea   = toupper(as.character(raw[[m$col_ea]])),
      oa   = toupper(as.character(raw[[m$col_oa]])),
      eaf  = eaf,
      se   = as.numeric(raw[[m$col_se]]),
      pval = as.numeric(raw[[m$col_pval]]),
      n    = if (nzchar(m$col_n) && m$col_n %in% names(raw))
               as.integer(raw[[m$col_n]]) else as.integer(m$total_n))
    d[, beta := if (m$effect_type == "OR")
        log(as.numeric(raw[[m$col_effect]])) else as.numeric(raw[[m$col_effect]])]
  }

  d[, chr := sub("^chr", "", chr)]
  d <- d[!is.na(rsid) & rsid != "" & !is.na(pos) & pos > 0 &
         is.finite(beta) & is.finite(se) & se > 0 &
         is.finite(pval) & pval >= 0 & pval <= 1]
  ## Only files whose identifiers are rsIDs are filtered on that pattern; the
  ## paralytic-syndromes file carries chromosome-position-allele identifiers
  ## and would otherwise be emptied.
  if (m$id_type == "rsid") {
    d <- d[grepl("^rs[0-9]+", rsid)]
    duplicate_ids <- d[, .N, by = rsid][N > 1L, rsid]
    if (length(duplicate_ids)) {
      message(m$dataset, ": dropping ", length(duplicate_ids),
              " duplicated rsID(s)")
      d <- d[!rsid %in% duplicate_ids]
    }
  }
  d[ea %in% c("A", "C", "G", "T") & oa %in% c("A", "C", "G", "T") &
    ea != oa]
}

## ---- allele reconciliation --------------------------------------------------

COMPLEMENT <- c(A = "T", T = "A", C = "G", G = "C")

## Four-way reconciliation of an outcome allele pair against an exposure allele
## pair: same order, swapped, strand-flipped same order, strand-flipped swapped.
## The outcome effect is reversed where the effect allele is swapped.
## Palindromic A/T and C/G variants are labelled and dropped by the caller,
## because the exposure study reports no allele frequency and they cannot be
## oriented.
align_alleles <- function(e_a1, e_a2, o_a1, o_a2, o_beta) {
  n    <- length(e_a1)
  mode <- character(n)
  beta <- rep(NA_real_, n)

  pal <- (e_a1 == "A" & e_a2 == "T") | (e_a1 == "T" & e_a2 == "A") |
         (e_a1 == "C" & e_a2 == "G") | (e_a1 == "G" & e_a2 == "C")
  mode[pal] <- "palindromic"

  ok    <- (o_a1 %in% names(COMPLEMENT)) & (o_a2 %in% names(COMPLEMENT))
  o_a1c <- COMPLEMENT[o_a1]
  o_a2c <- COMPLEMENT[o_a2]

  same        <- !pal & ok & e_a1 == o_a1  & e_a2 == o_a2
  swap        <- !pal & ok & e_a1 == o_a2  & e_a2 == o_a1
  strand_same <- !pal & ok & e_a1 == o_a1c & e_a2 == o_a2c & !same
  strand_swap <- !pal & ok & e_a1 == o_a2c & e_a2 == o_a1c & !swap

  mode[same]        <- "same";        beta[same]        <-  o_beta[same]
  mode[swap]        <- "swap";        beta[swap]        <- -o_beta[swap]
  mode[strand_same] <- "strand_same"; beta[strand_same] <-  o_beta[strand_same]
  mode[strand_swap] <- "strand_swap"; beta[strand_swap] <- -o_beta[strand_swap]
  mode[mode == ""]  <- "mismatch"

  list(mode = mode, beta = beta)
}

## ---- build reconciliation ---------------------------------------------------

## Match an outcome file that carries no rsID against the instrument set.
## Instrument positions are lifted from GRCh37 to GRCh38 with the UCSC chain
## file, only one-to-one mappings are kept, and the merge is on chromosome,
## position and the unordered allele pair. Positions that lift ambiguously, and
## positions claimed by more than one instrument after lifting, are dropped
## rather than resolved arbitrarily.
merge_on_lifted_position <- function(out, iv, chain_file = CHAIN_FILE) {
  if (!requireNamespace("rtracklayer", quietly = TRUE) ||
      !requireNamespace("GenomicRanges", quietly = TRUE))
    stop("rtracklayer and GenomicRanges are required to reconcile builds")
  if (!file.exists(chain_file))
    stop("Chain file not found: ", chain_file)

  iv  <- as.data.table(iv)
  out <- as.data.table(out)
  out[, chr := as.character(chr)]

  chain <- rtracklayer::import.chain(chain_file)
  gr19  <- GenomicRanges::GRanges(
    seqnames = paste0("chr", iv$chr),
    ranges   = IRanges::IRanges(start = iv$pos, end = iv$pos),
    rsid     = iv$rsid)
  lifted <- rtracklayer::liftOver(gr19, chain)

  n_mapped <- lengths(lifted)
  message(sprintf("Build reconciliation: %d of %d instruments lift one to one",
                  sum(n_mapped == 1L), length(n_mapped)))
  gr38 <- unlist(lifted[n_mapped == 1L])

  ## Instrument-side columns are named apart from the outcome's own, because the
  ## outcome carries an identifier column of the same name holding a different
  ## kind of value.
  lift <- data.table(
    rsid_iv = S4Vectors::mcols(gr38)$rsid,
    chr38   = sub("^chr", "", as.character(GenomicRanges::seqnames(gr38))),
    pos38   = GenomicRanges::start(gr38))
  lift <- merge(lift, iv[, .(rsid_iv = rsid, ea_iv = ea, oa_iv = oa)],
                by = "rsid_iv")

  clash <- lift[, .N, by = .(chr38, pos38)][N > 1L]
  if (nrow(clash)) {
    lift <- lift[!paste(chr38, pos38) %in% paste(clash$chr38, clash$pos38)]
    message(sprintf("Build reconciliation: %d position(s) dropped as ambiguous",
                    nrow(clash)))
  }

  merged <- merge(out, lift, by.x = c("chr", "pos"), by.y = c("chr38", "pos38"))
  if (!nrow(merged)) return(merged[0])

  al <- align_alleles(merged$ea_iv, merged$oa_iv, merged$ea, merged$oa,
                      merged$beta)
  merged[, allele_mode := al$mode]
  merged <- merged[allele_mode %in% c("same", "swap", "strand_same", "strand_swap")]

  ## The matched rows now carry the instrument identifier, so the rest of the
  ## pipeline can treat this outcome like any other.
  merged[, rsid := rsid_iv]
  merged[, `:=`(rsid_iv = NULL, ea_iv = NULL, oa_iv = NULL)]
  message(sprintf("Build reconciliation: %d outcome rows matched on position and alleles",
                  nrow(merged)))
  merged
}

## ---- linkage-disequilibrium proxy search ------------------------------------

## Candidate proxies for one index variant, from the reference panel, ordered by
## descending r squared. A non-zero PLINK exit status, a missing output file and
## an empty result are distinguished from one another and returned as a status
## so that the caller can record why no proxy was available.
find_proxies <- function(target_rsid, bfile = REF_BFILE,
                         r2 = PROXY_R2, kb = PROXY_KB, plink_bin = PLINK) {
  tmp  <- tempfile()
  args <- c("--bfile", path.expand(bfile),
            "--r2", "in-phase", "with-freqs",
            "--ld-snp", target_rsid,
            "--ld-window-kb", kb,
            "--ld-window", 999999,
            "--ld-window-r2", r2,
            "--out", tmp)
  status <- suppressWarnings(system2(plink_bin, args, stdout = FALSE, stderr = FALSE))
  ld_file <- paste0(tmp, ".ld")

  if (status != 0)
    return(list(proxies = data.table(), status = paste0("plink_exit_", status)))
  if (!file.exists(ld_file))
    return(list(proxies = data.table(), status = "no_ld_output"))
  ld <- tryCatch(fread(ld_file), error = function(err) NULL)
  if (is.null(ld) || !nrow(ld))
    return(list(proxies = data.table(), status = "empty_ld"))

  proxies <- ld[SNP_B != target_rsid & R2 >= r2,
                .(proxy_rsid = SNP_B, r2 = R2,
                  proxy_chr = CHR_B, proxy_pos = BP_B)]
  list(proxies = proxies[order(-r2)], status = "OK")
}

## One proxy per index variant per outcome, taken as the highest-r-squared
## candidate that satisfies all four conditions:
##   present in the full exposure summary statistics,
##   present in the full outcome summary statistics,
##   not already used as a proxy for another index variant,
##   not already among the directly matched instruments.
## The proxy is then analysed with its own exposure and outcome associations
## rather than inheriting those of the index variant. Every index variant is
## recorded, whether or not a proxy was found, with the reason where not.
fetch_proxies <- function(missing, exposure_full, outcome_full, direct_rsids,
                          index_positions = NULL,
                          r2 = PROXY_R2, kb = PROXY_KB) {
  empty_log <- data.table(target = character(), proxy = character(),
                          r2 = numeric(), distance_bp = integer(),
                          ld_panel = character(), status = character())
  if (!length(missing))
    return(list(proxy_rsids = character(), log = empty_log))

  used    <- character()
  records <- list()

  for (target in missing) {
    res <- find_proxies(target, r2 = r2, kb = kb)

    if (res$status != "OK" || !nrow(res$proxies)) {
      records[[length(records) + 1L]] <- data.table(
        target = target, proxy = NA_character_, r2 = NA_real_,
        distance_bp = NA_integer_, ld_panel = "1000G_EUR",
        status = if (res$status == "OK") "no_proxy_above_r2" else res$status)
      next
    }

    valid <- res$proxies[proxy_rsid %in% exposure_full$rsid &
                         proxy_rsid %in% outcome_full$rsid &
                         !proxy_rsid %in% used &
                         !proxy_rsid %in% direct_rsids]

    if (!nrow(valid)) {
      records[[length(records) + 1L]] <- data.table(
        target = target, proxy = NA_character_, r2 = NA_real_,
        distance_bp = NA_integer_, ld_panel = "1000G_EUR",
        status = "no_valid_proxy_in_both")
      next
    }

    best <- valid[1]
    used <- c(used, best$proxy_rsid)
    d <- if (!is.null(index_positions) && target %in% names(index_positions))
      abs(best$proxy_pos - index_positions[[target]]) else NA_integer_

    records[[length(records) + 1L]] <- data.table(
      target = target, proxy = best$proxy_rsid, r2 = best$r2,
      distance_bp = as.integer(d), ld_panel = "1000G_EUR",
      status = "used")
  }

  log <- if (length(records)) rbindlist(records, fill = TRUE) else empty_log
  list(proxy_rsids = log[status == "used", proxy], log = log)
}

## ---- gene symbol reconciliation against the expression reference ------------
## These constants are fixed before any bootstrap is run and are not expanded
## after results have been seen.

## Panel symbols that the reference records under an earlier symbol.
GENE_ALIASES <- list(KIFBP = c("KIFBP", "KIF1BP", "KIAA1279"))

## Panel symbols with no unambiguous reference row. NKX2-1 has no NKX2-1 row,
## and its candidate label TTF1 is both the approved symbol of a different gene
## and a legacy alias of NKX2-1, so it cannot be assigned. It is excluded from
## the expression analysis only and is retained everywhere else.
CTD_NOT_REPRESENTED <- list("NKX2-1" = "unresolved label; TTF1 is ambiguous")

## Frozen evaluable counts.
EXPECTED_HSCR_EWCE_N   <- 22L
EXPECTED_GREEN8_EWCE_N <- 8L

## Resolve one panel symbol against a reference background. Returns the matched
## reference symbol, or NA with match_type "not_represented".
match_ctd_gene <- function(gene, bg) {
  cands   <- unique(c(gene, GENE_ALIASES[[gene]]))
  matched <- cands[cands %in% bg][1]
  if (is.na(matched))
    return(list(matched_ctd_gene = NA_character_,
                match_type = "not_represented"))
  list(matched_ctd_gene = matched,
       match_type = if (identical(matched, gene)) "exact" else "alias")
}
