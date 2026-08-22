## Expression-weighted cell-type enrichment of the HSCR gene panel in a
## fetal-gut single-cell reference (Elmentaite et al. 2021), Level-1
## annotation, 28 cell types, followed by the gene-size-controlled arms.
##
## HSCR23 is the primary panel. Green8 is a nested evidence-tier sensitivity
## analysis, not an independent replication. The panel was curated for
## established HSCR relevance, so enrichment in enteric lineages is expected;
## this analysis characterises the panel and does not test the MR results.
##
## Output: S8A to S8G; see inst/outputs.csv

source("config.R")
source("R/00_helpers.R")
suppressMessages({library(data.table); library(EWCE); library(ewceData)})

## --------------------------------------------------------------------------
## Primary, stability and leave-one-gene-out analyses
## --------------------------------------------------------------------------

ctd   <- readRDS("inst/ctd_elmentaite_fetal_gut.rds")
panel <- fread("inst/hscr23_panel.csv")

panels <- list(HSCR23 = panel$gene,
               Green8 = panel[tier == PANEL_NESTED]$gene)

## ---- panel to reference overlap, written before any bootstrap ---------------
bg1 <- unique(rownames(ctd[[EWCE_LEVEL]]$specificity))

overlap <- rbindlist(lapply(panel$gene, function(g) {
  m <- match_ctd_gene(g, bg1)
  data.table(annotLevel = EWCE_LEVEL, input_gene = g,
             PanelApp_tier = panel[gene == g]$tier,
             matched_reference_gene = m$matched_ctd_gene,
             match_type = m$match_type,
             in_HSCR23 = TRUE,
             in_Green8 = g %in% panels$Green8,
             evaluable = m$match_type != "not_represented")
}))
fwrite(overlap, file.path(DIR_OUT, "S8F_panel_reference_overlap.csv"))

n23 <- sum(overlap$evaluable)
n8  <- sum(overlap$evaluable & overlap$in_Green8)
excluded <- overlap[match_type == "not_represented", input_gene]

## The evaluable counts and the identity of the excluded set are fixed in
## advance and must match exactly.
if (!setequal(excluded, names(CTD_NOT_REPRESENTED)))
  stop("Unexpected reference exclusion set: ", paste(sort(excluded), collapse = ", "),
       "; expected ", paste(sort(names(CTD_NOT_REPRESENTED)), collapse = ", "))
stopifnot(n23 == EXPECTED_HSCR_EWCE_N, n8 == EXPECTED_GREEN8_EWCE_N)
message(sprintf("HSCR23 %d of %d evaluable; Green8 %d of 8; excluded: %s",
                n23, nrow(panel), n8, paste(excluded, collapse = ", ")))

## ---- core runner -----------------------------------------------------------
## sctSpecies_origin is set explicitly. The default is mouse, and the value
## participates in background construction, so it is not left implicit.
if (!"sctSpecies_origin" %in% names(formals(EWCE::bootstrap_enrichment_test)))
  stop("This EWCE build has no sctSpecies_origin argument.")

run_ewce <- function(genes, reps, tag, size_control = FALSE, background = NULL) {
  bg_lvl   <- if (is.null(background)) unique(rownames(ctd[[EWCE_LEVEL]]$specificity))
              else background
  resolved <- vapply(genes, function(g) match_ctd_gene(g, bg_lvl)$matched_ctd_gene,
                     character(1))
  hits     <- unname(resolved[!is.na(resolved)])
  missing  <- genes[is.na(resolved)]

  unexpected <- setdiff(missing, names(CTD_NOT_REPRESENTED))
  if (length(unexpected))
    stop("Unexpected gene(s) missing from the reference: ",
         paste(unexpected, collapse = ", "))

  set.seed(EWCE_SEED)
  res <- EWCE::bootstrap_enrichment_test(
    sct_data          = ctd,
    hits              = hits,
    bg                = bg_lvl,
    sctSpecies        = "human",
    genelistSpecies   = "human",
    sctSpecies_origin = "human",
    reps              = reps,
    annotLevel        = EWCE_LEVEL,
    geneSizeControl   = size_control,
    mtc_method        = "BH",
    no_cores          = 1,
    store_gene_data   = FALSE)

  d <- as.data.table(res$results)
  if ("q" %in% names(d)) setnames(d, "q", "q_EWCE_raw")
  setnames(d, "p", "p_EWCE_raw")

  ## EWCE returns p = 0 when no replicate exceeds the observed value. The
  ## exceedance count is recovered from the raw p value and reported with a
  ## plus-one correction; the reconstruction is checked before it is used.
  n_exact <- d$p_EWCE_raw * reps
  n_round <- as.integer(round(n_exact))
  dev     <- max(abs(n_exact - n_round), na.rm = TRUE)
  if (!is.finite(dev) || dev > 1e-6)
    stop(sprintf("Exceedance-count reconstruction deviates by %g", dev))

  d[, n_exceed    := n_round]
  d[, p_empirical := (n_exceed + 1) / (reps + 1)]
  d[, q_BH        := p.adjust(p_empirical, method = "BH")]
  d[, `:=`(tag = tag, annotLevel = EWCE_LEVEL, reps = reps,
           n_hits_input = length(genes), n_hits_used = length(hits),
           missing_genes = paste(missing, collapse = ";"),
           seed = EWCE_SEED, geneSizeControl = size_control)]
  d[order(p_empirical, -sd_from_mean)]
}

## ---- primary analyses and Monte-Carlo stability ----------------------------
main <- stab <- list()
for (n in names(panels)) {
  main[[n]] <- cbind(Panel = n,
                     run_ewce(panels[[n]], EWCE_REPS_MAIN, paste0(n, "_main")))
  stab[[n]] <- cbind(Panel = n,
                     run_ewce(panels[[n]], EWCE_REPS_AUX,  paste0(n, "_stability")))
}
fwrite(main$HSCR23, file.path(DIR_OUT, "S8A_hscr23.csv"))
fwrite(main$Green8, file.path(DIR_OUT, "S8B_green8.csv"))
fwrite(rbindlist(stab, fill = TRUE), file.path(DIR_OUT, "S8G_stability.csv"))

## ---- leave one gene out ----------------------------------------------------
## Prespecified for both panels rather than conditional on the primary result.
## An iteration that returns nothing stops the run, so the reported number of
## iterations always equals the number completed.
loo <- list()
for (n in names(panels)) {
  evaluable <- panels[[n]][
    vapply(panels[[n]],
           function(g) !is.na(match_ctd_gene(g, bg1)$matched_ctd_gene), logical(1))]
  for (g in evaluable) {
    r <- run_ewce(setdiff(panels[[n]], g), EWCE_REPS_AUX,
                  sprintf("%s_LOO_drop_%s", n, g))
    if (!nrow(r)) stop("Leave-one-out returned nothing for ", g)
    loo[[paste(n, g)]] <- cbind(Panel = n, gene_omitted = g, r)
  }
  if (length(grep(paste0("^", n, " "), names(loo))) != length(evaluable))
    stop("Incomplete leave-one-out for ", n)
}
loo <- rbindlist(loo, fill = TRUE)
loo[, q_BH_LOO := p.adjust(p_empirical, method = "BH"), by = .(Panel, gene_omitted)]
fwrite(loo, file.path(DIR_OUT, "S8C_leave_one_gene_out.csv"))

## ---- technical checks ------------------------------------------------------
## These are separate from the biological result and stop the run on failure.
sp <- ctd[[EWCE_LEVEL]]$specificity
checks <- c(
  reference_dimensions = ncol(sp) == 28L && nrow(sp) == 25775L,
  neural_crest_present = any(grepl("neural.?crest",   colnames(sp), ignore.case = TRUE)),
  enteric_neuron_present = any(grepl("enteric.?neuron", colnames(sp), ignore.case = TRUE)),
  hscr23_rows = nrow(main$HSCR23) == 28L,
  green8_rows = nrow(main$Green8) == 28L,
  finite_values = all(vapply(list(main$HSCR23, main$Green8), function(d)
    all(is.finite(d$fold_change), is.finite(d$sd_from_mean),
        is.finite(d$p_empirical), is.finite(d$q_BH)), logical(1))))
if (!all(checks))
  stop("Cell-type enrichment technical checks failed: ",
       paste(names(checks)[!checks], collapse = ", "))
message("Cell-type enrichment technical checks passed.")

## --------------------------------------------------------------------------
## Gene-size-controlled arms and matching diagnostics
## --------------------------------------------------------------------------

REPS       <- EWCE_REPS_AUX
DIAG_REPS  <- 2000L
EXPECT_CT  <- 28L

BG    <- unique(rownames(ctd[[EWCE_LEVEL]]$specificity))

## ---- panel to reference labels ---------------------------------------------
map_panel <- function(genes) {
  m <- rbindlist(lapply(genes, function(g)
    as.data.table(match_ctd_gene(g, BG))[, input_gene := g]))
  m[match_type != "not_represented"]
}
m23 <- map_panel(panel$gene)
m8  <- map_panel(panel[tier == PANEL_NESTED]$gene)
hits23 <- m23$matched_ctd_gene
hits8  <- m8$matched_ctd_gene

if (nrow(m23) != EXPECTED_HSCR_EWCE_N || nrow(m8) != EXPECTED_GREEN8_EWCE_N)
  stop("Unexpected evaluable hit-set size: HSCR23 ", nrow(m23),
       ", Green8 ", nrow(m8))

## ---- frozen symbol to Ensembl map ------------------------------------------
SYMMAP <- fread("inst/symbol_to_ensembl_map.csv", colClasses = "character")
if (!identical(sort(names(SYMMAP)), sort(c("target", "Gene.Symbol"))))
  stop("inst/symbol_to_ensembl_map.csv must have columns target and Gene.Symbol")
SYMMAP <- unique(SYMMAP[nzchar(target) & nzchar(Gene.Symbol)])

## ---- transcript length and GC content --------------------------------------
TL <- as.data.table(ewceData::ensembl_transcript_lengths_GCcontent())
req <- c("transcript_length", "percentage_gene_gc_content", "ensembl_gene_id")
if (!all(req %in% names(TL)))
  stop("ewceData table columns changed: ", paste(names(TL), collapse = ", "))

## Coverage of the reference background, checked before anything is run.
cov <- merge(SYMMAP[Gene.Symbol %in% BG],
             unique(TL[!is.na(transcript_length), .(target = ensembl_gene_id)]),
             by = "target")
cov_sym <- unique(cov$Gene.Symbol)
missing_annotation <- setdiff(c(hits23, hits8), cov_sym)
if (length(missing_annotation))
  stop("Hit genes without length annotation: ",
       paste(missing_annotation, collapse = ", "))

## Per-gene metrics aggregated over transcripts, on the same scale that the
## EWCE control network matches on.
al  <- merge(TL[!is.na(transcript_length)], SYMMAP,
             by.x = "ensembl_gene_id", by.y = "target", allow.cartesian = TRUE)
byg <- al[, .(len_mean = mean(transcript_length),
              gc_mean  = mean(percentage_gene_gc_content)),
          by = .(gene_symbol = Gene.Symbol)]
bg_byg <- byg[gene_symbol %in% BG]

## Under geneSizeControl = TRUE the control network can only be built from
## genes carrying length data, so the effective background is smaller than the
## one used by the uncontrolled analysis. Arm B makes that difference explicit.
BG_RESTRICTED <- sort(cov_sym)
stopifnot(all(BG_RESTRICTED %in% BG), !anyDuplicated(BG_RESTRICTED),
          all(hits23 %in% BG_RESTRICTED), all(hits8 %in% BG_RESTRICTED))
message(sprintf("Background: %d genes full, %d annotated",
                length(BG), length(BG_RESTRICTED)))

## ---- offline substitution for the control-network gene table ---------------
## The patch is applied inside a function so that on.exit() has the intended
## scope; at the top level of a sourced script it would fire immediately.
N_PATCH_CALLS <- 0L
shim_all_genes <- function(...) {
  N_PATCH_CALLS <<- N_PATCH_CALLS + 1L
  as.data.frame(SYMMAP)
}

with_patched_orthogene <- function(expr) {
  orig <- get("all_genes", envir = asNamespace("orthogene"))
  assignInNamespace("all_genes", shim_all_genes, ns = "orthogene")
  on.exit(assignInNamespace("all_genes", orig, ns = "orthogene"), add = TRUE)

  probe <- orthogene::all_genes(species = "human", method = "gprofiler",
                                ensure_filter_nas = FALSE, verbose = FALSE)
  if (!is.data.frame(probe) ||
      !identical(sort(names(probe)), sort(c("target", "Gene.Symbol"))) ||
      nrow(probe) != nrow(SYMMAP) || N_PATCH_CALLS < 1L)
    stop("The local gene table was not substituted")
  force(expr)
}

## ---- run one arm ------------------------------------------------------------
## sctSpecies_origin is set explicitly. The default is mouse, and the value
## participates in background construction, so it is not left implicit.
if (!"sctSpecies_origin" %in% names(formals(EWCE::bootstrap_enrichment_test)))
  stop("This EWCE build has no sctSpecies_origin argument.")

run_native <- function(hits, label, gsc, bg_use) {
  message(sprintf("%s: geneSizeControl=%s, background %d genes, %d replicates",
                  label, gsc, length(bg_use), REPS))
  set.seed(EWCE_SEED)
  EWCE::bootstrap_enrichment_test(
    sct_data = ctd, hits = hits, bg = bg_use,
    reps = REPS, annotLevel = EWCE_LEVEL,
    geneSizeControl = gsc,
    genelistSpecies = "human", sctSpecies = "human",
    sctSpecies_origin = "human",
    no_cores = 1L, mtc_method = "BH", sort_results = TRUE, verbose = FALSE)
}

RR <- with_patched_orthogene(list(
  C23 = run_native(hits23, "HSCR23_C_length_GC_controlled",   TRUE,  BG_RESTRICTED),
  C8  = run_native(hits8,  "Green8_C_length_GC_controlled",   TRUE,  BG_RESTRICTED),
  B23 = run_native(hits23, "HSCR23_B_restricted_uncontrolled", FALSE, BG_RESTRICTED),
  B8  = run_native(hits8,  "Green8_B_restricted_uncontrolled", FALSE, BG_RESTRICTED),
  A23 = run_native(hits23, "HSCR23_A_full_uncontrolled",       FALSE, BG),
  A8  = run_native(hits8,  "Green8_A_full_uncontrolled",       FALSE, BG)))

null_arms <- names(RR)[vapply(RR, is.null, logical(1))]
if (length(null_arms))
  stop("Incomplete three-arm run; these arms returned nothing: ",
       paste(null_arms, collapse = ", "))
for (nm in names(RR)) {
  d <- as.data.table(RR[[nm]]$results)
  if (nrow(d) != EXPECT_CT || uniqueN(d$CellType) != EXPECT_CT)
    stop(nm, ": expected ", EXPECT_CT, " distinct cell types, obtained ", nrow(d))
  need <- c("fold_change", "sd_from_mean", "p", "q")
  bad  <- need[vapply(need, function(k) !all(is.finite(d[[k]])), logical(1))]
  if (length(bad)) stop(nm, ": non-finite values in ", paste(bad, collapse = ", "))
}

## One verification probe plus one control network per controlled arm.
if (N_PATCH_CALLS < 3L)
  stop("At least one controlled arm did not build a control network.")

## ---- harmonise the p-value convention with the rest of the study ------------
## EWCE native: p = n_exceed / reps, which can be exactly zero.
## Reported   : p = (n_exceed + 1) / (reps + 1), as used throughout.
tidy <- function(r, label) {
  d <- as.data.table(r$results)
  ne_raw <- d$p * REPS
  ne     <- round(ne_raw)
  dev    <- max(abs(ne_raw - ne))
  if (!is.finite(dev) || dev > 1e-6)
    stop(label, ": exceedance count cannot be recovered (max deviation ",
         signif(dev, 3), ")")
  d[, `:=`(analysis = label, reps = REPS, seed = EWCE_SEED,
           n_exceed = as.integer(ne),
           p_EWCE_native = p, q_EWCE_native = q)]
  d[, p_plus_one := (n_exceed + 1) / (REPS + 1)]
  d[, q_plus_one := p.adjust(p_plus_one, method = "BH")]
  d[order(p_plus_one, -sd_from_mean)]
}

out <- rbindlist(lapply(names(RR), function(nm) {
  lab <- c(C23 = "HSCR23_C_length_GC_controlled",
           C8  = "Green8_C_length_GC_controlled",
           B23 = "HSCR23_B_restricted_uncontrolled",
           B8  = "Green8_B_restricted_uncontrolled",
           A23 = "HSCR23_A_full_uncontrolled",
           A8  = "Green8_A_full_uncontrolled")[nm]
  tidy(RR[[nm]], lab)
}), fill = TRUE)
out[, arm   := sub("^.*_([ABC])_.*$", "\\1", analysis)]
out[, panel := sub("_.*$", "", analysis)]
fwrite(out, file.path(DIR_OUT, "S8D_gene_size_control.csv"))

## ---- matching diagnostics ---------------------------------------------------
## The control network is inspected by calling EWCE's own network builder, so
## the diagnostics describe the sets EWCE actually samples rather than a
## reimplementation. A smaller replicate count is used because these are
## distributional summaries, not hypothesis tests; the count is recorded.
len_of <- setNames(byg$len_mean, byg$gene_symbol)
gc_of  <- setNames(byg$gc_mean,  byg$gene_symbol)

diag_one <- function(hits, pan) {
  net <- with_patched_orthogene(
    getFromNamespace("prepare_genesize_control_network", "EWCE")(
      hits = hits, bg = BG_RESTRICTED, reps = DIAG_REPS,
      no_cores = 1L, sctSpecies = "human", genelistSpecies = "human",
      verbose = FALSE))
  M <- as.matrix(net$list_network)
  n_hits <- length(net$hits)

  ## Rows must be replicates and columns hit genes; the orientation is checked
  ## rather than assumed.
  if (ncol(M) != n_hits && nrow(M) == n_hits) M <- t(M)
  if (nrow(M) != DIAG_REPS || ncol(M) != n_hits)
    stop(pan, ": unexpected control-network dimensions ",
         nrow(M), " x ", ncol(M))
  if (!is.character(M[1, 1]))
    stop(pan, ": control network does not contain gene symbols")
  if (anyNA(len_of[M]) || anyNA(gc_of[M]))
    stop(pan, ": sampled control genes without length or GC annotation")

  dup_counts     <- apply(M, 1, function(r) sum(duplicated(r)))
  distinct_sizes <- apply(M, 1, function(r) length(unique(r)))

  L <- matrix(len_of[M], nrow = nrow(M))
  G <- matrix(gc_of[M],  nrow = nrow(M))
  boot_logL <- rowMeans(log10(L), na.rm = TRUE)
  boot_GC   <- rowMeans(G,        na.rm = TRUE)
  hit_logL  <- mean(log10(len_of[net$hits]), na.rm = TRUE)
  hit_GC    <- mean(gc_of[net$hits],         na.rm = TRUE)

  ## Unmatched comparator: uniform draws of the same size from the same universe.
  set.seed(EWCE_SEED)
  unm <- replicate(DIAG_REPS, {
    s <- sample(BG_RESTRICTED, n_hits, replace = FALSE)
    c(mean(log10(len_of[s]), na.rm = TRUE), mean(gc_of[s], na.rm = TRUE))
  })

  data.table(
    Panel = pan, diag_reps = DIAG_REPS, n_hits = n_hits,
    n_background_annotated = length(BG_RESTRICTED),
    hits_len_mean   = mean(len_of[net$hits], na.rm = TRUE),
    hits_len_median = median(len_of[net$hits], na.rm = TRUE),
    hits_len_IQR    = IQR(len_of[net$hits], na.rm = TRUE),
    bg_len_mean     = mean(bg_byg$len_mean),
    bg_len_median   = median(bg_byg$len_mean),
    bg_len_IQR      = IQR(bg_byg$len_mean),
    hits_gc_mean    = mean(gc_of[net$hits], na.rm = TRUE),
    hits_gc_median  = median(gc_of[net$hits], na.rm = TRUE),
    hits_gc_IQR     = IQR(gc_of[net$hits], na.rm = TRUE),
    bg_gc_mean      = mean(bg_byg$gc_mean),
    bg_gc_median    = median(bg_byg$gc_mean),
    bg_gc_IQR       = IQR(bg_byg$gc_mean),
    ## These are not standardised mean differences between two groups. They are
    ## z scores of the hit-set mean relative to the distribution of bootstrap-set
    ## means, computed under unmatched and under matched sampling. Matching has
    ## worked if the matched value is much closer to zero than the unmatched one.
    z_mean_logLen_unmatched = (hit_logL - mean(unm[1, ])) / sd(unm[1, ]),
    z_mean_logLen_matched   = (hit_logL - mean(boot_logL)) / sd(boot_logL),
    z_mean_GC_unmatched     = (hit_GC   - mean(unm[2, ])) / sd(unm[2, ]),
    z_mean_GC_matched       = (hit_GC   - mean(boot_GC))  / sd(boot_GC),
    hits_annotated       = sum(net$hits %in% names(len_of)),
    hits_requested       = length(hits),
    sets_with_duplicate_gene   = sum(dup_counts > 0),
    min_distinct_genes_per_set = min(distinct_sizes),
    max_distinct_genes_per_set = max(distinct_sizes),
    set_size_always_equals_n_hits = all(distinct_sizes == n_hits))
}

S8E <- rbindlist(list(diag_one(hits23, "HSCR23"), diag_one(hits8, "Green8")))
fwrite(S8E, file.path(DIR_OUT, "S8E_matching_quality.csv"))
