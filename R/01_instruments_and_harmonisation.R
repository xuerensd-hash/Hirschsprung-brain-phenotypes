## Instrument construction and harmonisation against each outcome.
##
## Instruments are selected from the exposure GWAS and LD-clumped, then matched
## to each outcome, with a linkage-disequilibrium proxy admitted where an
## instrument is absent. Four harmonised versions are written per outcome:
## harmonisation action 2 or 3, exact-only or proxy-enabled. The action-2
## proxy-enabled version is primary.
##
## Output: instruments.rds, S1A_instruments.csv, S1B_selection_parameters.csv,
##         S1C_selection_flow.csv, harmonised/<outcome>_<version>.rds,
##         S2A_harmonisation_flow.csv, S2B_proxy_log.csv

source("config.R")
source("R/00_helpers.R")
suppressMessages({library(data.table); library(TwoSampleMR); library(ieugwasr)})

if (is.na(PLINK))
  stop("PLINK 1.9 not found. Install it on the PATH or set HSCR_MR_PLINK.")
ref_files <- paste0(REF_BFILE, c(".bed", ".bim", ".fam"))
if (any(!file.exists(ref_files)))
  stop("Reference-panel file(s) not found: ",
       paste(ref_files[!file.exists(ref_files)], collapse = ", "))

## --------------------------------------------------------------------------
## Instrument selection
## --------------------------------------------------------------------------

meta    <- fread("inst/datasets.csv")
out_meta <- meta[role == "outcome"]
if (nrow(out_meta) != length(OUTCOMES) ||
    !setequal(out_meta$dataset, OUTCOMES) || anyDuplicated(out_meta$dataset))
  stop("The primary-outcome rows in inst/datasets.csv do not match config.R")
bad_n <- out_meta[trait_type == "cc" &
                  (ncase + ncontrol != total_n |
                   abs(case_fraction - ncase / total_n) > 1e-6), dataset]
if (length(bad_n))
  stop("Sample counts or case fractions disagree for: ",
       paste(bad_n, collapse = ", "))
exp_meta <- meta[role == "exposure" & dataset == "HSCR"]
if (nrow(exp_meta) != 1L ||
    exp_meta$ncase + exp_meta$ncontrol != exp_meta$total_n)
  stop("The HSCR sample counts in inst/datasets.csv are incomplete or inconsistent")
exp_raw <- read_gwas(exp_meta)

flow <- data.table(stage = "Variants read by the analysis pipeline",
                   n = nrow(exp_raw))

## The exposure GWAS reports no effect-allele frequency. The reference panel
## is used for allele checking and clumping only; no frequency is written
## into the exposure data, so palindromic variants cannot be oriented and are
## dropped at harmonisation.
exp <- exp_raw[pval < P_INSTRUMENT]
flow <- rbind(flow, data.table(stage = sprintf("P < %g", P_INSTRUMENT),
                               n = nrow(exp)))

ref_bim <- fread(paste0(REF_BFILE, ".bim"),
                 col.names = c("chr", "rsid", "cm", "pos", "a1", "a2"))
exp_in_ref <- exp[rsid %in% ref_bim$rsid]
flow <- rbind(flow,
  data.table(stage = "Present in the 1000 Genomes European reference",
             n = nrow(exp_in_ref)),
  data.table(stage = "Absent from the reference and dropped",
             n = nrow(exp) - nrow(exp_in_ref)))

clumped <- ld_clump(
  dat        = data.frame(rsid = exp_in_ref$rsid, pval = exp_in_ref$pval),
  clump_kb   = CLUMP_KB,
  clump_r2   = CLUMP_R2,
  plink_bin  = PLINK,
  bfile      = REF_BFILE
)
flow <- rbind(flow,
  data.table(stage = "Independent instruments after LD clumping",
             n = nrow(clumped)),
  data.table(stage = "Removed by LD clumping",
             n = nrow(exp_in_ref) - nrow(clumped)))

iv <- exp_in_ref[rsid %in% clumped$rsid]

## Per-variant strength. R2 is on the observed scale; the exposure GWAS
## reports no allele frequency, so neither an allele-frequency-based R2 nor a
## liability-scale R2 is computable from the summary data.
iv[, F_stat := (beta / se)^2]
iv[, R2_approx_observed_scale := F_stat / (F_stat + (EXPOSURE_NCASE +
                                                    EXPOSURE_NCONTROL) - 2)]

params <- data.table(
  parameter = c("selection_p_threshold", "clump_r2", "clump_window",
                "ld_reference", "eaf_available", "palindromic_handling"),
  value = c(format(P_INSTRUMENT), format(CLUMP_R2),
            paste0(CLUMP_KB / 1000, " Mb"), "1000 Genomes EUR", "no",
            "all palindromic variants dropped"))

dir.create(DIR_OUT, showWarnings = FALSE, recursive = TRUE)
saveRDS(iv, file.path(DIR_OUT, "instruments.rds"))
fwrite(iv,     file.path(DIR_OUT, "S1A_instruments.csv"))
fwrite(params, file.path(DIR_OUT, "S1B_selection_parameters.csv"))
fwrite(flow,   file.path(DIR_OUT, "S1C_selection_flow.csv"))

## --------------------------------------------------------------------------
## Harmonisation
## --------------------------------------------------------------------------

iv <- readRDS(file.path(DIR_OUT, "instruments.rds"))

## The exposure GWAS is needed in full so that a proxy can be required to carry
## its own exposure association rather than inherit the index variant's.
exposure_full <- exp_raw
index_pos <- setNames(as.list(iv$pos), iv$rsid)

## A proxy is analysed with its own exposure association, so the exposure side
## is rebuilt per variant set rather than reused from the instrument table.
build_exposure <- function(rsids) {
  e <- rbind(iv[rsid %in% rsids],
             as.data.table(exposure_full)[rsid %in% setdiff(rsids, iv$rsid)],
             fill = TRUE)
  format_data(as.data.frame(e), type = "exposure",
              snp_col = "rsid", beta_col = "beta", se_col = "se",
              effect_allele_col = "ea", other_allele_col = "oa",
              pval_col = "pval")
}

dir.create(file.path(DIR_OUT, "harmonised"), showWarnings = FALSE, recursive = TRUE)
flow <- proxy_logs <- list()

for (o in OUTCOMES) {
  m   <- meta[role == "outcome"][dataset == o]
  out <- read_gwas(m)

  ## Two outcomes are on GRCh38. Alzheimer's disease carries rsIDs and is
  ## merged on rsID. The paralytic-syndromes file carries chromosome, position
  ## and allele identifiers only, so exposure positions are lifted to GRCh38
  ## and merged on chromosome, position and unordered allele pair.
  if (m$build == "hg38" && m$id_type == "cpra")
    out <- merge_on_lifted_position(out, iv)

  direct  <- intersect(iv$rsid, out$rsid)
  missing <- setdiff(iv$rsid, direct)

  ## One proxy per index variant, used once per outcome, required to be present
  ## in both the exposure and the outcome summary statistics.
  ##
  ## The proxy search needs rsIDs across the whole outcome file. After build
  ## reconciliation the paralytic-syndromes table retains only the rows matched
  ## to an instrument, so no candidate proxy can be looked up there. That
  ## outcome is therefore analysed exact-only, and the proxy-enabled version is
  ## identical to the exact version.
  if (m$id_type == "cpra") {
    pr <- list(proxy_rsids = character(),
               log = data.table(target = as.character(missing),
                                proxy = NA_character_, r2 = NA_real_,
                                distance_bp = NA_integer_,
                                ld_panel = "1000G_EUR",
                                status = "exact_only_no_rsid_in_outcome"))
  } else {
    pr <- fetch_proxies(missing, exposure_full, out, direct,
                        index_positions = index_pos)
  }
  proxy_logs[[o]] <- cbind(outcome = o, pr$log)

  variant_maps <- list(
    exact = data.table(SNP = direct, index_snp = direct, match_type = "direct"),
    proxy = rbind(
      data.table(SNP = direct, index_snp = direct, match_type = "direct"),
      pr$log[status == "used",
             .(SNP = proxy, index_snp = target, match_type = "proxy")],
      fill = TRUE))

  for (mode in names(variant_maps)) {
    snp_map <- unique(variant_maps[[mode]], by = "SNP")
    ed <- build_exposure(snp_map$SNP)
    od <- format_data(as.data.frame(out), type = "outcome",
                      snps = ed$SNP,
                      snp_col = "rsid", beta_col = "beta", se_col = "se",
                      effect_allele_col = "ea", other_allele_col = "oa",
                      eaf_col = "eaf", pval_col = "pval")

    for (act in HARMONISE_ACTIONS) {
      h <- harmonise_data(ed, od, action = act)
      h$index_snp <- snp_map$index_snp[match(h$SNP, snp_map$SNP)]
      h$match_type <- snp_map$match_type[match(h$SNP, snp_map$SNP)]
      if (anyNA(h$index_snp))
        stop(o, ": index-to-analysis variant map is incomplete")

      ## Sample sizes and the assumed population prevalence are carried on the
      ## harmonised object. The prevalence is the population value used by the
      ## directionality analysis, not the case fraction of the study sample.
      h$samplesize.outcome <- m$total_n
      h$ncase.outcome      <- m$ncase
      h$ncontrol.outcome   <- m$ncontrol
      h$prevalence.outcome <- m$population_prevalence
      h$eaf_available.outcome <- m$eaf_available == "yes"

      tag <- sprintf("a%d_%s", act, mode)
      saveRDS(h, file.path(DIR_OUT, "harmonised",
                           sprintf("%s_%s.rds", o, tag)))

      if (tag == "a2_proxy") {
        pal <- sum(h$palindromic, na.rm = TRUE)
        flow[[o]] <- data.table(
          outcome               = o,
          n_hscr_iv             = nrow(iv),
          n_direct              = length(direct),
          n_proxied             = length(pr$proxy_rsids),
          n_harmonised_rows     = nrow(h),
          n_palindromic         = pal,
          n_palindromic_dropped = pal,
          n_mr_keep             = sum(h$mr_keep))
      }
    }
  }
}

fwrite(rbindlist(flow),       file.path(DIR_OUT, "S2A_harmonisation_flow.csv"))
fwrite(rbindlist(proxy_logs, fill = TRUE),
       file.path(DIR_OUT, "S2B_proxy_log.csv"))

## --------------------------------------------------------------------------
## External comparison datasets
## --------------------------------------------------------------------------
## The same instruments are harmonised against each external comparison file.
## No meta-analysis is performed; these are separate estimates.

dir.create(file.path(DIR_OUT, "replication"), showWarnings = FALSE, recursive = TRUE)
ext <- meta[role == "external comparison"]

for (i in seq_len(nrow(ext))) {
  e <- ext[i]
  if (!nzchar(e$file) || !file.exists(file.path(DIR_GWAS, e$file))) {
    message("External comparison file not found, skipped: ", e$dataset); next
  }
  y <- read_gwas(e)
  ## The FinnGen releases are on GRCh38 and carry rsIDs, so the merge is on
  ## rsID as for the other GRCh38 outcome.
  ed <- build_exposure(intersect(iv$rsid, y$rsid))
  od <- format_data(as.data.frame(y), type = "outcome", snps = ed$SNP,
                    snp_col = "rsid", beta_col = "beta", se_col = "se",
                    effect_allele_col = "ea", other_allele_col = "oa",
                    eaf_col = "eaf", pval_col = "pval")
  h <- harmonise_data(ed, od, action = 2)
  h$index_snp <- h$SNP
  h$match_type <- "direct"
  saveRDS(h, file.path(DIR_OUT, "replication",
                       sprintf("%s_%s.rds", e$dataset, e$endpoint)))
}
