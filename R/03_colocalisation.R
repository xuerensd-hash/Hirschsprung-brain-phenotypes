## Regional colocalisation for every panel gene by outcome combination, a
## prior-sensitivity sweep, and a post hoc multi-signal analysis of the
## chromosome 1 block anchored on WNT4.
##
## 23 panel genes x 12 outcomes = 276 combinations. The public exposure file
## contains no chromosome-X variants, so the 12 L1CAM combinations are not
## evaluable, leaving 264 autosomal combinations.
##
## Outcomes on GRCh38 are handled on their own coordinates. Alzheimer's disease
## carries rsIDs and is merged on rsID. The paralytic-syndromes file carries
## chromosome, position and allele identifiers only, so the exposure side is
## lifted to GRCh38 and merged on chromosome, position and unordered allele
## pair.
##
## Output: S7A_coloc.csv, S7B_p12_sweep.csv, S7C_chr1_susie.csv,
##         S7C_credible_sets.csv

source("config.R")
source("R/00_helpers.R")
suppressMessages({library(data.table); library(coloc); library(susieR)
                  library(rtracklayer); library(GenomicRanges)})

if (is.na(PLINK))
  stop("PLINK 1.9 not found. Install it on the PATH or set HSCR_MR_PLINK.")
if (!file.exists(CHAIN_FILE))
  stop("GRCh37-to-GRCh38 chain file not found: ", CHAIN_FILE)
ref_files <- paste0(REF_BFILE, c(".bed", ".bim", ".fam"))
if (any(!file.exists(ref_files)))
  stop("Reference-panel file(s) not found: ",
       paste(ref_files[!file.exists(ref_files)], collapse = ", "))

panel <- fread("inst/hscr23_panel.csv")
meta  <- fread("inst/datasets.csv")
panel_fields <- c("gene", "tier", "chr", "start_hg19", "end_hg19",
                  "start_hg38", "end_hg38")
if (!all(panel_fields %in% names(panel)) || nrow(panel) != 23L ||
    anyDuplicated(panel$gene))
  stop("inst/hscr23_panel.csv is incomplete or contains duplicate genes")
WINDOW_BP <- COLOC_WINDOW_KB * 1000L

## --------------------------------------------------------------------------
## Single-signal colocalisation over each gene window
## --------------------------------------------------------------------------

hscr <- read_gwas(meta[role == "exposure"][dataset == "HSCR"])

## The exposure is on GRCh37. It is lifted once to GRCh38 for the outcome that
## carries no rsID; only one-to-one mappings are kept.
chain    <- import.chain(CHAIN_FILE)
gr19     <- GRanges(paste0("chr", hscr$chr), IRanges(hscr$pos, hscr$pos))
lifted   <- liftOver(gr19, chain)
one_to_one <- lengths(lifted) == 1L
hscr_hg38  <- hscr[one_to_one][, pos38 := start(unlist(lifted[one_to_one]))]
message(sprintf("Exposure: %d of %d variants lift one to one to GRCh38",
                sum(one_to_one), length(one_to_one)))

not_evaluable <- function(gene, outcome, reason, qc = list()) {
  cbind(data.table(gene = gene$gene, PanelApp_tier = gene$tier, chr = gene$chr,
                   outcome = outcome, evaluable = FALSE, reason_not_eval = reason),
        if (length(qc)) as.data.table(qc) else NULL)
}

res <- sweep <- list()

for (o in OUTCOMES) {
  m <- meta[role == "outcome"][dataset == o]
  y <- read_gwas(m)
  message("Colocalisation: ", o)

  for (g in seq_len(nrow(panel))) {
    gene <- panel[g]
    key  <- paste(gene$gene, o, sep = "|")

    if (gene$chr == "X") {
      res[[key]] <- not_evaluable(gene, o,
        "chromosome X absent from the public exposure summary-statistics file")
      next
    }

    if (m$id_type == "cpra") {
      ## Position-based merge on the outcome's own build.
      lo <- gene$start_hg38 - WINDOW_BP; hi <- gene$end_hg38 + WINDOW_BP
      x  <- hscr_hg38[chr == gene$chr & pos38 >= lo & pos38 <= hi]
      yy <- y[chr == gene$chr & pos >= lo & pos <= hi]
      if (nrow(x) < COLOC_MIN_SHARED_SNPS || nrow(yy) < COLOC_MIN_SHARED_SNPS) {
        res[[key]] <- not_evaluable(gene, o, "fewer than 50 variants in region",
                                    list(n_region_x = nrow(x), n_region_y = nrow(yy)))
        next
      }
      xy <- merge(x[,  .(chr, pos38, ea_x = ea, oa_x = oa, beta_x = beta, se_x = se)],
                  yy[, .(chr, pos38 = pos, ea_y = ea, oa_y = oa,
                         beta_y = beta, se_y = se)],
                  by = c("chr", "pos38"), allow.cartesian = TRUE)
      ## A position carrying more than one allele pair cannot be assigned; both
      ## copies are removed.
      xy[, k := paste0(chr, ":", pos38)]
      dup <- xy$k[duplicated(xy$k) | duplicated(xy$k, fromLast = TRUE)]
      n_multi <- uniqueN(dup)
      xy <- xy[!k %in% dup][, k := NULL]
      xy[, position := pos38]

    } else {
      lo <- if (m$build == "hg38") gene$start_hg38 - WINDOW_BP else gene$start_hg19 - WINDOW_BP
      hi <- if (m$build == "hg38") gene$end_hg38   + WINDOW_BP else gene$end_hg19   + WINDOW_BP
      x  <- hscr[chr == gene$chr & pos >= gene$start_hg19 - WINDOW_BP &
                                   pos <= gene$end_hg19   + WINDOW_BP]
      yy <- y[chr == gene$chr & pos >= lo & pos <= hi]
      if (nrow(x) < COLOC_MIN_SHARED_SNPS || nrow(yy) < COLOC_MIN_SHARED_SNPS) {
        res[[key]] <- not_evaluable(gene, o, "fewer than 50 variants in region",
                                    list(n_region_x = nrow(x), n_region_y = nrow(yy)))
        next
      }
      xy <- merge(x[!is.na(rsid),  .(rsid, ea_x = ea, oa_x = oa,
                                     beta_x = beta, se_x = se, position = pos)],
                  yy[!is.na(rsid), .(rsid, ea_y = ea, oa_y = oa,
                                     beta_y = beta, se_y = se)],
                  by = "rsid")
      n_multi <- 0L
    }

    if (nrow(xy) < COLOC_MIN_SHARED_SNPS) {
      res[[key]] <- not_evaluable(gene, o, "fewer than 50 shared variants",
                                  list(n_multiallelic_dropped = n_multi))
      next
    }

    ## Four-way strand reconciliation. Palindromic variants on either side are
    ## dropped because the exposure has no allele frequency.
    al <- align_alleles(xy$ea_x, xy$oa_x, xy$ea_y, xy$oa_y, xy$beta_y)
    n_pal      <- sum(al$mode == "palindromic")
    n_mismatch <- sum(al$mode == "mismatch")
    xy[, `:=`(mode = al$mode, beta_y_aligned = al$beta)]
    xy <- xy[mode %in% c("same", "swap", "strand_same", "strand_swap")]

    if (nrow(xy) < COLOC_MIN_SHARED_SNPS) {
      res[[key]] <- not_evaluable(gene, o,
        "fewer than 50 variants after allele reconciliation",
        list(n_multiallelic_dropped = n_multi, n_palindromic_dropped = n_pal,
             n_allele_mismatch = n_mismatch))
      next
    }

    snp_id <- if (m$id_type == "cpra")
      sprintf("chr%s:%d_%s_%s", xy$chr, xy$position,
              pmin(xy$ea_x, xy$oa_x), pmax(xy$ea_x, xy$oa_x))
    else xy$rsid
    dup <- snp_id[duplicated(snp_id) | duplicated(snp_id, fromLast = TRUE)]
    if (length(dup)) {
      keep   <- !snp_id %in% dup
      xy     <- xy[keep]
      snp_id <- snp_id[keep]
      if (nrow(xy) < COLOC_MIN_SHARED_SNPS) {
        res[[key]] <- not_evaluable(gene, o,
          "fewer than 50 variants after duplicate removal",
          list(n_multiallelic_dropped = n_multi, n_palindromic_dropped = n_pal,
               n_allele_mismatch = n_mismatch))
        next
      }
    }

    d1 <- list(beta = xy$beta_x, varbeta = xy$se_x^2, snp = snp_id,
               position = xy$position, type = "cc",
               s = EXPOSURE_NCASE / (EXPOSURE_NCASE + EXPOSURE_NCONTROL),
               N = EXPOSURE_NCASE + EXPOSURE_NCONTROL)
    d2 <- if (m$trait_type == "cc")
      list(beta = xy$beta_y_aligned, varbeta = xy$se_y^2, snp = snp_id,
           position = xy$position, type = "cc",
           s = m$case_fraction, N = m$total_n)
    else
      list(beta = xy$beta_y_aligned, varbeta = xy$se_y^2, snp = snp_id,
           position = xy$position, type = "quant",
           sdY = m$sdY, N = m$total_n)

    err_x <- err_y <- NA_character_
    ok_x <- tryCatch({suppressMessages(check_dataset(d1)); TRUE},
                     error = function(e) {err_x <<- conditionMessage(e); FALSE})
    ok_y <- tryCatch({suppressMessages(check_dataset(d2)); TRUE},
                     error = function(e) {err_y <<- conditionMessage(e); FALSE})
    if (!(ok_x && ok_y)) {
      res[[key]] <- not_evaluable(gene, o,
        sprintf("check_dataset failed (exposure: %s; outcome: %s)",
                if (is.na(err_x)) "ok" else err_x,
                if (is.na(err_y)) "ok" else err_y),
        list(n_common = nrow(xy)))
      next
    }

    cc <- tryCatch({capture.output(z <- coloc.abf(d1, d2, p1 = COLOC_P1,
                                                  p2 = COLOC_P2, p12 = COLOC_P12)); z},
                   error = function(e) NULL)
    if (is.null(cc)) {
      res[[key]] <- not_evaluable(gene, o, "coloc.abf error",
                                  list(n_common = nrow(xy)))
      next
    }

    pp     <- as.list(cc$summary)
    p_both <- pp$PP.H3.abf + pp$PP.H4.abf
    res[[key]] <- data.table(
      gene = gene$gene, PanelApp_tier = gene$tier, chr = gene$chr,
      outcome = o, evaluable = TRUE, n_common = nrow(xy),
      n_multiallelic_dropped = n_multi, n_palindromic_dropped = n_pal,
      n_allele_mismatch = n_mismatch,
      min_p_x = min(2 * pnorm(-abs(xy$beta_x / xy$se_x))),
      min_p_y = min(2 * pnorm(-abs(xy$beta_y_aligned / xy$se_y))),
      PP0 = pp$PP.H0.abf, PP1 = pp$PP.H1.abf, PP2 = pp$PP.H2.abf,
      PP3 = pp$PP.H3.abf, PP4 = pp$PP.H4.abf, P_both = p_both,
      ## The conditional posterior is reported only when the regional evidence
      ## for a signal in both traits is not negligible.
      P_shared_both = if (p_both >= 0.10) pp$PP.H4.abf / p_both else NA_real_)

    pp4 <- vapply(P12_SWEEP, function(p12) {
      capture.output(z <- coloc.abf(d1, d2, p1 = COLOC_P1, p2 = COLOC_P2, p12 = p12))
      as.list(z$summary)$PP.H4.abf}, numeric(1))
    sweep[[key]] <- data.table(
      gene = gene$gene, outcome = o, n_points = length(P12_SWEEP),
      PP4_primary = pp4[which.min(abs(P12_SWEEP - COLOC_P12))],
      PP4_min = min(pp4), PP4_max = max(pp4),
      p12_at_max = P12_SWEEP[which.max(pp4)],
      n_points_ge_0.5 = sum(pp4 >= 0.5))
  }
}

fwrite(rbindlist(res, fill = TRUE), file.path(DIR_OUT, "S7A_coloc.csv"))
fwrite(rbindlist(sweep),            file.path(DIR_OUT, "S7B_p12_sweep.csv"))

## --------------------------------------------------------------------------
## Post hoc multi-signal analysis of the chromosome 1 block
## --------------------------------------------------------------------------
## Signed linkage disequilibrium is taken from the reference panel with PLINK
## --r square and checked with estimate_s_rss before each trait is fine-mapped;
## coloc.susie is applied only when both traits yield a credible set. This
## analysis is post hoc and is not part of the primary multiplicity family.

CHR        <- "1"
WNT4_START <- 22443300L
WNT4_END   <- 22470486L
WIN_LO     <- WNT4_START - 1000000L
WIN_HI     <- WNT4_END   + 1000000L
LANDMARK_RSID <- "rs11584713"
LANDMARK_POS  <- 22462143L

## Genes in the block, used for positional annotation of credible-set variants.
## Proximity is not gene attribution.
GENES <- data.table(
  gene  = c("ECE1", "CDC42", "WNT4", "ALPL", "RAP1GAP", "HSPG2"),
  start = c(21543740L, 22379120L, 22443300L, 21835884L, 21922714L, 22148738L),
  end   = c(21672034L, 22419306L, 22470486L, 21904911L, 22003875L, 22263750L))

OUT <- file.path(DIR_OUT, "chr1_susie")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

clean_region <- function(dt) {
  dt <- dt[chr == CHR & pos >= WIN_LO & pos <= WIN_HI & !is.na(rsid) & rsid != ""]
  dups <- dt[, .N, by = rsid][N > 1]
  if (nrow(dups)) dt <- dt[!rsid %in% dups$rsid]
  dt
}

e <- clean_region(hscr)[, .(rsid, chr_e = chr, pos_e = pos, ea_e = ea, oa_e = oa,
                            beta_e = beta, se_e = se, pval_e = pval)]
cog_meta <- meta[role == "outcome"][dataset == "CogPerf"]
o <- clean_region(read_gwas(cog_meta))[
       , .(rsid, chr_o = chr, pos_o = pos, ea_o = ea, oa_o = oa,
           beta_o = beta, se_o = se, pval_o = pval)]

mm <- merge(e, o, by = "rsid")[chr_e == chr_o & pos_e == pos_o]
if (nrow(mm) < 100) stop("Too few variants shared across the region")

al <- align_alleles(mm$ea_e, mm$oa_e, mm$ea_o, mm$oa_o, mm$beta_o)
mm[, `:=`(mode = al$mode, beta_o_aln = al$beta)]
mm <- mm[mode %in% c("same", "swap", "strand_same", "strand_swap")]
if (nrow(mm) < 100) stop("Too few variants after allele reconciliation")

## Two steps: subset the reference with --keep-allele-order, then compute the
## signed r matrix, so that the allele order used for the matrix is known.
snp_file  <- file.path(OUT, "snplist.txt")
ref_sub   <- file.path(OUT, "ref_sub")
ld_prefix <- file.path(OUT, "ld")
writeLines(mm$rsid, snp_file)

if (system(sprintf("%s --bfile %s --extract %s --keep-allele-order --make-bed --out %s",
                   shQuote(PLINK), shQuote(REF_BFILE),
                   shQuote(snp_file), shQuote(ref_sub)), ignore.stdout = TRUE) != 0L)
  stop("Reference subsetting failed")
if (system(sprintf("%s --bfile %s --keep-allele-order --r square --out %s",
                   shQuote(PLINK), shQuote(ref_sub), shQuote(ld_prefix)),
           ignore.stdout = TRUE) != 0L)
  stop("Linkage-disequilibrium calculation failed")

bim <- fread(paste0(ref_sub, ".bim"), header = FALSE,
             col.names = c("chr", "rsid", "cm", "pos", "a1", "a2"))
ld  <- as.matrix(fread(paste0(ld_prefix, ".ld"), header = FALSE))
stopifnot(nrow(ld) == nrow(bim), ncol(ld) == nrow(bim), !anyDuplicated(bim$rsid))

mm <- mm[rsid %in% bim$rsid][match(bim$rsid, rsid)]
stopifnot(identical(mm$rsid, bim$rsid))

lm_row <- bim[rsid == LANDMARK_RSID]
if (nrow(lm_row) == 1L) stopifnot(lm_row$chr == 1L, lm_row$pos == LANDMARK_POS)

## Reconcile both traits to the reference allele order; the sign applies to the
## exposure and to the already aligned outcome.
alr  <- align_alleles(mm$ea_e, mm$oa_e, bim$a1, bim$a2, rep(1, nrow(mm)))
keep <- alr$mode %in% c("same", "swap", "strand_same", "strand_swap")
mm   <- mm[keep]
sgn  <- alr$beta[keep]
ld   <- ld[keep, keep]
mm[, `:=`(beta_e_ref = beta_e * sgn, beta_o_ref = beta_o_aln * sgn)]

if (any(!is.finite(ld)))           stop("Linkage-disequilibrium matrix has non-finite values")
if (max(abs(ld - t(ld))) > 1e-8)   stop("Linkage-disequilibrium matrix is not symmetric")
if (max(abs(diag(ld) - 1)) > 1e-6) stop("Linkage-disequilibrium diagonal is not one")
dimnames(ld) <- list(mm$rsid, mm$rsid)

## Consistency between the summary statistics and the reference panel. This is
## a quality check on the reference, not a positive control.
n_exposure <- EXPOSURE_NCASE + EXPOSURE_NCONTROL
n_outcome  <- cog_meta$total_n
s_exposure <- tryCatch(estimate_s_rss(z = mm$beta_e_ref / mm$se_e, R = ld,
                                      n = n_exposure, method = "null-mle"),
                       error = function(err) NA_real_)
s_outcome  <- tryCatch(estimate_s_rss(z = mm$beta_o_ref / mm$se_o, R = ld,
                                      n = n_outcome, method = "null-mle"),
                       error = function(err) NA_real_)
message(sprintf("estimate_s_rss: exposure %.4f, outcome %.4f", s_exposure, s_outcome))

D_e <- list(beta = mm$beta_e_ref, varbeta = mm$se_e^2, snp = mm$rsid,
            position = mm$pos_e, type = "cc",
            s = EXPOSURE_NCASE / n_exposure, N = n_exposure, LD = ld)
D_o <- list(beta = mm$beta_o_ref, varbeta = mm$se_o^2, snp = mm$rsid,
            position = mm$pos_e, type = "quant",
            sdY = cog_meta$sdY, N = n_outcome, LD = ld)
check_dataset(D_e, req = "LD")
check_dataset(D_o, req = "LD")

S_e <- runsusie(D_e, L = SUSIE_L, coverage = SUSIE_COVERAGE, min_abs_corr = 0.5,
                estimate_prior_variance = TRUE, estimate_residual_variance = FALSE)
S_o <- runsusie(D_o, L = SUSIE_L, coverage = SUSIE_COVERAGE, min_abs_corr = 0.5,
                estimate_prior_variance = TRUE, estimate_residual_variance = FALSE)

positional_annot <- function(positions) {
  vapply(positions, function(p) {
    inside <- GENES[start <= p & end >= p, gene]
    if (length(inside)) paste(inside, collapse = ",")
    else {
      near <- GENES[, .(gene, d = pmin(abs(start - p), abs(end - p)))][order(d)][1]
      sprintf("nearest %s (%.1f kb)", near$gene, near$d / 1000)
    }
  }, character(1))
}

collect_cs <- function(S, trait) {
  if (is.null(S$sets$cs) || !length(S$sets$cs)) return(NULL)
  rbindlist(lapply(seq_along(S$sets$cs), function(i) {
    idx <- S$sets$cs[[i]]
    data.table(trait = trait, credible_set = i, rsid = mm$rsid[idx],
               position = mm$pos_e[idx], PIP = S$pip[idx],
               annotation = positional_annot(mm$pos_e[idx]))
  }))
}
fwrite(rbindlist(list(collect_cs(S_e, "HSCR"), collect_cs(S_o, "CogPerf"))),
       file.path(DIR_OUT, "S7C_credible_sets.csv"))

if (is.null(S_e$sets$cs) || !length(S_e$sets$cs) ||
    is.null(S_o$sets$cs) || !length(S_o$sets$cs)) {
  fwrite(data.table(status = "not estimable",
                    reason = "at least one trait yielded no credible set",
                    n_variants = nrow(mm),
                    estimate_s_rss_exposure = s_exposure,
                    estimate_s_rss_outcome = s_outcome),
         file.path(DIR_OUT, "S7C_chr1_susie.csv"))
} else {
  cres <- coloc.susie(S_e, S_o, p1 = COLOC_P1, p2 = COLOC_P2, p12 = COLOC_P12)
  if (is.null(cres$summary) || !nrow(cres$summary)) {
    fwrite(data.table(status = "not estimable",
                      reason = "no signal pair produced results",
                      n_variants = nrow(mm),
                      estimate_s_rss_exposure = s_exposure,
                      estimate_s_rss_outcome = s_outcome),
           file.path(DIR_OUT, "S7C_chr1_susie.csv"))
  } else {
    ss  <- as.data.table(cres$summary)
    rr  <- as.data.table(cres$results)
    pp4_cols <- grep("^SNP\\.PP\\.H4", names(rr), value = TRUE)
    top <- rbindlist(lapply(seq_along(pp4_cols), function(k) {
      j <- which.max(rr[[pp4_cols[k]]])
      data.table(signal_pair = k, hit1 = ss$hit1[k], hit2 = ss$hit2[k],
                 PP4 = ss$PP.H4.abf[k], top_variant = rr$snp[j],
                 top_variant_PP4 = rr[[pp4_cols[k]]][j])
    }))
    top[mm, position := i.pos_e, on = c(top_variant = "rsid")]
    top[, `:=`(annotation = positional_annot(position), status = "ok",
               estimate_s_rss_exposure = s_exposure,
               estimate_s_rss_outcome = s_outcome)]
    fwrite(top, file.path(DIR_OUT, "S7C_chr1_susie.csv"))
  }
}
