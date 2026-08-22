## Analysis parameters. Every script sources this file and takes all
## thresholds, windows and paths from it.

## ---- paths ---------------------------------------------------------------
## Directories are set by the user. No summary statistics are distributed
## with this repository; see README.md for the access conditions of each
## source dataset.
DIR_GWAS   <- Sys.getenv("HSCR_MR_GWAS",   "data/gwas")
DIR_REF    <- Sys.getenv("HSCR_MR_REF",    "data/1000G_EUR")
DIR_OUT    <- Sys.getenv("HSCR_MR_OUT",    "output")
## PLINK 1.9 binary. Taken from HSCR_MR_PLINK if set, then from the PATH.
PLINK <- local({
  p <- Sys.getenv("HSCR_MR_PLINK", "")
  if (nzchar(p) && file.exists(p)) return(p)
  w <- unname(Sys.which("plink"))
  if (nzchar(w)) return(w)
  NA_character_
})

## UCSC chain file used to reconcile GRCh37 and GRCh38 coordinates.
CHAIN_FILE <- Sys.getenv("HSCR_MR_CHAIN", "inst/hg19ToHg38.over.chain")

## PLINK binary-fileset prefix for the reference panel. HSCR_MR_REF may be
## given either as the prefix itself or as a directory holding EUR.bed, .bim
## and .fam.
REF_BFILE <- local({
  r <- path.expand(DIR_REF)
  if (file.exists(paste0(r, ".bim"))) r
  else if (file.exists(file.path(r, "EUR.bim"))) file.path(r, "EUR")
  else r
})

## ---- exposure ------------------------------------------------------------
EXPOSURE          <- "HSCR"
EXPOSURE_NCASE    <- 170
EXPOSURE_NCONTROL <- 4717

## ---- instrument selection ------------------------------------------------
P_INSTRUMENT   <- 5e-6
CLUMP_R2       <- 0.001
CLUMP_KB       <- 10000
P_THRESH_ALT   <- c(5e-7, 5e-8)     # threshold sensitivity analysis

## ---- harmonisation -------------------------------------------------------
HARMONISE_ACTIONS <- c(2, 3)
PROXY_R2          <- 0.8
PROXY_KB          <- 250

## ---- outcomes ------------------------------------------------------------
OUTCOMES <- c("AD", "ADHD", "AN", "Anxiety_WorryCluster", "ASD", "BD",
              "CogPerf", "CP_G80_G83", "MDD_Broad", "PD", "SCZ", "TicDisorder")
OUTCOMES_QUANT <- c("CogPerf", "Anxiety_WorryCluster")

## ---- multiplicity --------------------------------------------------------
ALPHA_PRIMARY     <- 0.05 / length(OUTCOMES)   # 4.17e-3
ALPHA_REPLICATION <- 0.05 / 10                 # 5.0e-3, phenotype-matched set

## ---- sensitivity analyses ------------------------------------------------
PRESSO_PERMUTATIONS <- 10000
RAPS_LOSS           <- "huber"
HSCR_PREVALENCE     <- c(1/10000, 1/5000, 1/3000)

## Case fractions examined for the paralytic-syndromes outcome: the assumed
## population prevalence, two intermediate values, the design-level fraction
## and the analysis-file fraction.
CP_CASE_FRACTIONS   <- c(0.0016, 0.005, 0.010, 0.0145472, 0.015209)

## ---- locus-informed removal ---------------------------------------------
PANEL_ID       <- 63            # Genomics England PanelApp, Familial HSCR
PANEL_VERSION  <- "1.11"
PANEL_ACCESSED <- "2026-07-29"
PANEL_TIERS    <- c("Green", "Amber")          # HSCR23
PANEL_NESTED   <- "Green"                      # Green8
LHLO_WINDOWS_KB <- c(500, 1000, 2000)
CALIBRATION_EXACT_MAX <- 5000   # enumerate exactly below this, else sample
CALIBRATION_DRAWS     <- 10000

## ---- colocalisation ------------------------------------------------------
COLOC_WINDOW_KB <- 100
COLOC_P1  <- 1e-4
COLOC_P2  <- 1e-4
COLOC_P12 <- 1e-5
COLOC_MIN_SHARED_SNPS <- 50
P12_SWEEP <- 10^seq(-8, -4, length.out = 41)
SUSIE_L        <- 10
SUSIE_COVERAGE <- 0.95

## ---- cell-type enrichment ------------------------------------------------
EWCE_REPS_MAIN <- 100000
EWCE_REPS_AUX  <- 10000          # leave-one-gene-out and gene-size control
EWCE_LEVEL     <- 1
EWCE_SEED      <- 42

## No global seed is set here. Each stochastic analysis sets its own seed
## immediately before the call that uses it.
