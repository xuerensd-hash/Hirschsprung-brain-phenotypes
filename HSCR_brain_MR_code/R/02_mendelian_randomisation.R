## Primary Mendelian randomisation, sensitivity analyses, instrument
## influence, locus-informed removal, external comparison and power.
##
## Estimator: multiplicative random-effects IVW with correction for
## under-dispersion, TwoSampleMR::mr_ivw (the package default), in which
##   SE = SE_fixed * max( sqrt(Q/(k-1)), 1 )
## so the standard error is not reduced below its fixed-effect value when an
## instrument set is under-dispersed.
##
## Output: S3 to S6 and S10 tables; see inst/outputs.csv

source("config.R")
source("R/00_helpers.R")
suppressMessages({library(data.table); library(TwoSampleMR); library(MRPRESSO)
                  library(mr.raps)})

## --------------------------------------------------------------------------
## Primary estimates
## --------------------------------------------------------------------------

meta <- fread("inst/datasets.csv")

res <- list()

for (o in OUTCOMES) {
  h <- readRDS(file.path(DIR_OUT, "harmonised", sprintf("%s_a2_proxy.rds", o)))
  d <- as.data.table(h)[mr_keep == TRUE]

  ivw <- mr(h, method_list = "mr_ivw")
  het <- mr_heterogeneity(h, method_list = "mr_ivw")

  k <- ivw$nsnp
  Q <- het$Q
  binary <- !(o %in% OUTCOMES_QUANT)

  res[[o]] <- data.table(
    outcome      = o,
    effect_scale = if (binary) "log-odds / OR (binary)" else "original GWAS scale",
    n_iv         = k,
    beta         = ivw$b,
    Q            = Q,
    Q_p          = het$Q_pval,
    Q_over_k1    = Q / (k - 1),
    under_dispersed = (Q / (k - 1)) < 1,
    se           = ivw$se,
    P            = ivw$pval,
    OR           = if (binary) exp(ivw$b) else NA_real_,
    CI_low       = if (binary) exp(ivw$b - 1.96 * ivw$se) else ivw$b - 1.96 * ivw$se,
    CI_high      = if (binary) exp(ivw$b + 1.96 * ivw$se) else ivw$b + 1.96 * ivw$se)
}

out <- rbindlist(res)
out[, bonferroni_pass := P < ALPHA_PRIMARY]
out[, BH_q := p.adjust(P, method = "BH")]
setorder(out, P)
fwrite(out, file.path(DIR_OUT, "S3_primary_MR.csv"))

## --------------------------------------------------------------------------
## Sensitivity, pleiotropy and directionality
## --------------------------------------------------------------------------

Q <- egg <- alt <- presso <- raps <- steiger <- list()

for (o in OUTCOMES) {
  h <- readRDS(file.path(DIR_OUT, "harmonised", sprintf("%s_a2_proxy.rds", o)))
  d <- as.data.frame(h)[h$mr_keep, ]

  Q[[o]]   <- cbind(outcome = o, mr_heterogeneity(h, method_list = "mr_ivw"))
  egg[[o]] <- cbind(outcome = o, mr_pleiotropy_test(h))

  ## Alternative estimators reported alongside the primary IVW estimate.
  alt[[o]] <- cbind(outcome = o,
                    mr(h, method_list = c("mr_weighted_median",
                                          "mr_egger_regression"))[
                      , c("method", "nsnp", "b", "se", "pval")])

  set.seed(42)
  p <- mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
                 SdOutcome = "se.outcome", SdExposure = "se.exposure",
                 OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = d,
                 NbDistribution = PRESSO_PERMUTATIONS, SignifThreshold = 0.05)
  ## The outlier-corrected row exists only when MR-PRESSO detects outliers.
  main_res <- p$`Main MR results`
  has_corrected <- nrow(main_res) > 1 && !is.na(main_res$`Causal Estimate`[2])
  distortion <- p$`MR-PRESSO results`$`Distortion Test`
  outlier_idx <- if (is.list(distortion)) distortion$`Outliers Indices` else NULL
  outlier_idx <- outlier_idx[!is.na(outlier_idx)]
  n_outliers <- if (!length(outlier_idx) ||
                    any(grepl("no significant|not available",
                              as.character(outlier_idx), ignore.case = TRUE)))
    0L else length(outlier_idx)
  presso[[o]] <- data.table(
    outcome        = o,
    raw_beta       = main_res$`Causal Estimate`[1],
    raw_pval       = main_res$`P-value`[1],
    corrected_beta = if (has_corrected) main_res$`Causal Estimate`[2] else NA_real_,
    corrected_pval = if (has_corrected) main_res$`P-value`[2] else NA_real_,
    n_outliers     = n_outliers,
    global_p       = p$`MR-PRESSO results`$`Global Test`$Pvalue)

  r <- mr.raps(d$beta.exposure, d$beta.outcome, d$se.exposure, d$se.outcome,
               loss.function = RAPS_LOSS)
  raps[[o]] <- data.table(outcome = o, beta = r$beta.hat, se = r$beta.se,
                          pval = 2 * pnorm(-abs(r$beta.hat / r$beta.se)),
                          loss = RAPS_LOSS)

  ## Steiger directionality. The exposure GWAS has no allele frequency, so the
  ## harmonised outcome-side frequency is used for both traits. Outcomes whose
  ## own file also lacks a frequency are recorded as not estimable.
  eaf_ok <- isTRUE(unique(d$eaf_available.outcome)) && !all(is.na(d$eaf.outcome))
  for (prev in HSCR_PREVALENCE) {
    if (!eaf_ok) {
      steiger[[paste(o, prev)]] <- data.table(
        outcome = o, hscr_prevalence = prev, status = "not estimable",
        reason = "no effect-allele frequency in either the exposure or the outcome file")
      next
    }
    dd <- d
    dd$r.exposure <- get_r_from_lor(dd$beta.exposure, dd$eaf.outcome,
                                    EXPOSURE_NCASE, EXPOSURE_NCONTROL, prev)
    dd$r.outcome  <- if (o %in% OUTCOMES_QUANT)
        get_r_from_bsen(dd$beta.outcome, dd$se.outcome, dd$samplesize.outcome)
      else get_r_from_lor(dd$beta.outcome, dd$eaf.outcome,
                          dd$ncase.outcome, dd$ncontrol.outcome,
                          unique(dd$prevalence.outcome))
    st <- directionality_test(dd)
    steiger[[paste(o, prev)]] <- cbind(outcome = o, hscr_prevalence = prev,
                                       status = "estimable", st)
  }
}

fwrite(rbindlist(Q),       file.path(DIR_OUT, "S4A_cochran_Q.csv"))
fwrite(rbindlist(alt),     file.path(DIR_OUT, "S4F_alternative_estimators.csv"))
fwrite(rbindlist(egg),     file.path(DIR_OUT, "S4B_egger_intercept.csv"))
fwrite(rbindlist(presso),  file.path(DIR_OUT, "S4C_mr_presso.csv"))
fwrite(rbindlist(raps),    file.path(DIR_OUT, "S4D_mr_raps.csv"))
fwrite(rbindlist(steiger, fill = TRUE),
       file.path(DIR_OUT, "S4E_steiger.csv"))

## --------------------------------------------------------------------------
## Per-instrument influence and leave-one-out
## --------------------------------------------------------------------------

loo <- single <- versions <- list()

for (o in OUTCOMES) {
  h <- readRDS(file.path(DIR_OUT, "harmonised", sprintf("%s_a2_proxy.rds", o)))
  full <- mr(h, method_list = "mr_ivw")

  ## Per-instrument Wald ratios. The inverse-variance weight of instrument i
  ## is w_i = 1/se_i^2, which equals (beta_exposure_i / se_outcome_i)^2 under
  ## the first-order NOME approximation used by mr_singlesnp.
  ss <- as.data.table(mr_singlesnp(h))
  ss <- ss[!grepl("^All - ", SNP)]
  ss[, IVW_weight_fraction := (1 / se^2) / sum(1 / se^2)]
  single[[o]] <- cbind(outcome = o, ss)

  l <- as.data.table(mr_leaveoneout(h, method = mr_ivw))
  l <- l[SNP != "All"]
  l[, delta_beta := b - full$b]
  loo[[o]] <- cbind(outcome = o, l)

  for (tag in c("a2_proxy", "a3_proxy", "a2_exact", "a3_exact")) {
    f <- file.path(DIR_OUT, "harmonised", sprintf("%s_%s.rds", o, tag))
    if (!file.exists(f)) next
    m <- mr(readRDS(f), method_list = "mr_ivw")
    versions[[paste(o, tag)]] <- data.table(outcome = o, version = tag,
                                            nsnp = m$nsnp, b = m$b,
                                            se = m$se, pval = m$pval)
  }
}

fwrite(rbindlist(loo),      file.path(DIR_OUT, "S5A_leave_one_out.csv"))
fwrite(rbindlist(single),   file.path(DIR_OUT, "S5B_single_snp.csv"))
fwrite(rbindlist(versions), file.path(DIR_OUT, "S5C_harmonisation_version.csv"))

## --------------------------------------------------------------------------
## Locus-informed removal and deletion calibration
## --------------------------------------------------------------------------

panel <- fread("inst/hscr23_panel.csv")
panel_fields <- c("gene", "tier", "chr", "start_hg19", "end_hg19")
if (!all(panel_fields %in% names(panel)) || nrow(panel) != 23L ||
    anyDuplicated(panel$gene) || sum(panel$tier == "Green") != 8L)
  stop("inst/hscr23_panel.csv does not match the expected 23-gene panel")
panels <- list(HSCR23 = panel,
               Green8 = panel[tier == PANEL_NESTED])

in_window <- function(chr, pos, genes, kb) {
  any(genes$chr == chr & pos >= genes$start_hg19 - kb * 1000 &
      pos <= genes$end_hg19 + kb * 1000)
}

res <- removed <- calib <- list()

for (o in OUTCOMES) {
  h  <- readRDS(file.path(DIR_OUT, "harmonised", sprintf("%s_a2_proxy.rds", o)))
  d  <- as.data.table(h)[mr_keep == TRUE]
  full <- mr(h, method_list = "mr_ivw")

  for (pn in names(panels)) {
    for (kb in LHLO_WINDOWS_KB) {
      hit <- d[, mapply(in_window, chr.exposure, pos.exposure,
                        MoreArgs = list(genes = panels[[pn]], kb = kb))]
      keep <- h[!(h$SNP %in% d$SNP[hit]), ]
      m <- mr(keep, method_list = "mr_ivw")

      res[[paste(o, pn, kb)]] <- data.table(
        outcome = o, panel = pn, window = paste0(kb, "kb"),
        n_full = full$nsnp, n_excl = sum(hit), n_post = m$nsnp,
        excl_rsids = paste(d$SNP[hit], collapse = ";"),
        beta_full = full$b, P_full = full$pval,
        beta_post = m$b, se_post = m$se, P_post = m$pval,
        delta_beta = m$b - full$b)

      removed[[paste(o, pn, kb)]] <- data.table(
        outcome = o, panel = pn, window = paste0(kb, "kb"),
        snp_removed = d$SNP[hit], chr = d$chr.exposure[hit],
        pos_hg19 = d$pos.exposure[hit])

      ## Calibration. A strength-matched comparator for the highest-F
      ## instrument does not exist among the surviving non-panel instruments,
      ## so the procedure reduces to same-count unmatched deletion. Where the
      ## combinatorial space is small enough the enumeration is exact and
      ## carries no Monte-Carlo error.
      n_del <- sum(hit)
      if (n_del > 0 && n_del < nrow(d)) {
        pool <- d$SNP[!hit]
        n_comb <- choose(length(pool), n_del)
        combos <- if (n_comb <= CALIBRATION_EXACT_MAX)
          combn(pool, n_del, simplify = FALSE) else
          replicate(CALIBRATION_DRAWS, sample(pool, n_del), simplify = FALSE)
        null_delta <- vapply(combos, function(s) {
          mr(h[!(h$SNP %in% s), ], method_list = "mr_ivw")$b - full$b
        }, numeric(1))
        obs <- abs(m$b - full$b)
        p_emp <- if (n_comb <= CALIBRATION_EXACT_MAX)
          mean(abs(null_delta) >= obs) else
          (sum(abs(null_delta) >= obs) + 1) / (length(null_delta) + 1)
        calib[[paste(o, pn, kb)]] <- data.table(
          outcome = o, panel = pn, window = paste0(kb, "kb"),
          n_removed = n_del, enumeration = if (n_comb <= CALIBRATION_EXACT_MAX)
            "exact" else "sampled",
          n_combinations = length(null_delta),
          observed_abs_delta = obs,
          null_median = median(abs(null_delta)),
          null_p2.5 = quantile(abs(null_delta), 0.025),
          null_p97.5 = quantile(abs(null_delta), 0.975),
          descriptive_P = p_emp)
      }
    }
  }
}

fwrite(rbindlist(res),     file.path(DIR_OUT, "S5D_locus_removal.csv"))
fwrite(rbindlist(calib),   file.path(DIR_OUT, "S5E_calibration.csv"))
fwrite(rbindlist(removed), file.path(DIR_OUT, "S5E_removed_instruments.csv"))

## --------------------------------------------------------------------------
## External comparison
## --------------------------------------------------------------------------

endpoints <- fread("inst/datasets.csv")[role == "external comparison"]
primary   <- fread(file.path(DIR_OUT, "S3_primary_MR.csv"))

classify <- function(p_prim, p_repl, same_direction, evaluable) {
  if (!evaluable)                            return("Not-evaluable")
  if (!same_direction)                       return("Discordant")
  if (p_prim < ALPHA_PRIMARY &&
      p_repl < ALPHA_REPLICATION)            return("Multiplicity-supported")
  if (p_prim < 0.05 && p_repl < 0.05)        return("Nominally-supported")
  if (p_prim < 0.05 && p_repl >= 0.05)       return("Primary-only")
  if (p_prim >= 0.05 && p_repl < 0.05)       return("Replication-only")
  "Direction-only"
}

res <- list()
for (i in seq_len(nrow(endpoints))) {
  e <- endpoints[i]
  h <- readRDS(file.path(DIR_OUT, "replication",
                         sprintf("%s_%s.rds", e$dataset, e$endpoint)))
  m <- mr(h, method_list = "mr_ivw")
  p <- primary[outcome == e$dataset]

  res[[i]] <- data.table(
    outcome = e$dataset, comparison = e$endpoint,
    b_prim = p$beta, se_prim = p$se, p_prim = p$P, bh_prim = p$BH_q,
    b_repl = m$b, se_repl = m$se, p_repl = m$pval,
    bonf_repl = m$pval < ALPHA_REPLICATION,
    direction_concordant = sign(p$beta) == sign(m$b),
    classification_scope = e$scope,
    concordance_class = if (e$scope == "phenotype_matched")
      classify(p$P, m$pval, sign(p$beta) == sign(m$b), TRUE) else
      "related-construct comparison, not classified")
}

out <- rbindlist(res)
out[classification_scope == "phenotype_matched",
    bh_repl := p.adjust(p_repl, method = "BH")]
fwrite(out,       file.path(DIR_OUT, "S6A_external_consistency.csv"))
fwrite(endpoints, file.path(DIR_OUT, "S6B_endpoints.csv"))

## --------------------------------------------------------------------------
## Minimum detectable effects and threshold sensitivity
## --------------------------------------------------------------------------

iv <- readRDS(file.path(DIR_OUT, "instruments.rds"))

## Minimum detectable effect at 80% power under the standardised-exposure
## approximation of Burgess (2014). These are expressed per 1-SD increase in
## the standardised exposure and are not on the primary log-odds-liability
## scale, so they are not directly comparable with the reported estimates.
mde <- function(R2, N, s, alpha) {
  z <- qnorm(1 - alpha / 2) + qnorm(0.80)
  if (is.na(s)) z / sqrt(N * R2) else z / sqrt(N * R2 * s * (1 - s))
}

R2_sum <- sum(iv$R2_approx_observed_scale)
power <- meta[role == "outcome", .(outcome = dataset, total_n, case_fraction)][
  , `:=`(sum_R2_exposure = R2_sum,
         MDE_b_a0.05  = mapply(mde, R2_sum, total_n, case_fraction, 0.05),
         MDE_b_aBonf  = mapply(mde, R2_sum, total_n, case_fraction,
                               ALPHA_PRIMARY))]
## The minimum detectable effect is on the standardised-exposure scale. Odds
## ratios are given for binary outcomes only; quantitative outcomes keep the
## beta scale.
power[, binary := !(outcome %in% OUTCOMES_QUANT)]
power[, `:=`(MDE_OR_a0.05 = ifelse(binary, exp(MDE_b_a0.05), NA_real_),
             MDE_OR_aBonf = ifelse(binary, exp(MDE_b_aBonf), NA_real_))]
fwrite(power, file.path(DIR_OUT, "S10A_power.csv"))

## Paralytic-syndromes directionality across case-fraction assumptions. The
## study-level and analysis-file fractions differ, and the population
## prevalence is lower than either, so the analysis is repeated over the grid
## in config.R crossed with the three exposure prevalences.
cp <- meta[role == "outcome"][dataset == "CP_G80_G83"]
h  <- readRDS(file.path(DIR_OUT, "harmonised", "CP_G80_G83_a2_proxy.rds"))
d  <- as.data.frame(h)[h$mr_keep, ]

cp_rows <- list()
for (prev in HSCR_PREVALENCE) {
  for (s in CP_CASE_FRACTIONS) {
    dd <- d
    n  <- cp$total_n
    dd$ncase.outcome    <- round(n * s)
    dd$ncontrol.outcome <- n - round(n * s)
    dd$r.exposure <- get_r_from_lor(dd$beta.exposure, dd$eaf.outcome,
                                    EXPOSURE_NCASE, EXPOSURE_NCONTROL, prev)
    dd$r.outcome  <- get_r_from_lor(dd$beta.outcome, dd$eaf.outcome,
                                    dd$ncase.outcome, dd$ncontrol.outcome, s)
    st <- directionality_test(dd)
    cp_rows[[paste(prev, s)]] <- cbind(
      outcome = "CP_G80_G83", hscr_prevalence = prev, cp_case_fraction = s, st)
  }
}
fwrite(rbindlist(cp_rows, fill = TRUE),
       file.path(DIR_OUT, "S10B_cp_case_fraction_sensitivity.csv"))

## Primary IVW re-estimated at stricter instrument-selection thresholds.
res <- list()
for (p_thr in c(P_INSTRUMENT, P_THRESH_ALT)) {
  keep <- iv[pval < p_thr]$rsid
  for (o in OUTCOMES) {
    h <- readRDS(file.path(DIR_OUT, "harmonised",
                           sprintf("%s_a2_proxy.rds", o)))
    if (!"index_snp" %in% names(h))
      stop("Re-run R/01_instruments_and_harmonisation.R before threshold sensitivity")
    h <- h[h$index_snp %in% keep, ]
    if (sum(h$mr_keep) < 2) next
    m   <- mr(h, method_list = "mr_ivw")
    het <- mr_heterogeneity(h, method_list = "mr_ivw")
    ss  <- as.data.table(mr_singlesnp(h))[!grepl("^All - ", SNP)]
    ## Quantitative outcomes stay on their original GWAS scale and are not
    ## exponentiated.
    binary <- !(o %in% OUTCOMES_QUANT)
    top_weight <- ss[SNP == "rs2505994", (1 / se^2) / sum(1 / ss$se^2)]
    if (!length(top_weight)) top_weight <- NA_real_
    res[[paste(o, p_thr)]] <- data.table(
      outcome = o, exposure_P_threshold = p_thr, n_iv = m$nsnp,
      effect_scale = if (binary) "log-odds / OR" else "original GWAS scale",
      beta = m$b, Q_over_k1 = het$Q / (m$nsnp - 1),
      se = m$se, P = m$pval,
      OR = if (binary) exp(m$b) else NA_real_,
      CI_low  = if (binary) exp(m$b - 1.96 * m$se) else m$b - 1.96 * m$se,
      CI_high = if (binary) exp(m$b + 1.96 * m$se) else m$b + 1.96 * m$se,
      rs2505994_IVW_weight_fraction = top_weight)
  }
}
fwrite(rbindlist(res, fill = TRUE),
       file.path(DIR_OUT, "S10C_threshold_sensitivity.csv"))
