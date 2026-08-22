## Builds the cell-type data object used by R/04_cell_type_enrichment.R from
## the published fetal-gut single-cell atlas of Elmentaite et al. (2021).
##
## The atlas is not redistributed here. Set HSCR_MR_ATLAS to a prepared RDS
## containing a genes-by-cells count matrix named `counts` and a matching
## Level-1 annotation vector named `level1class`. The source atlas is listed in
## inst/datasets.csv. The script checks the dimensions of the resulting object.
##
## Output: inst/ctd_elmentaite_fetal_gut.rds

source("config.R")
suppressMessages({library(data.table); library(EWCE); library(Matrix)})

ATLAS <- Sys.getenv("HSCR_MR_ATLAS", "")
if (!nzchar(ATLAS) || !file.exists(ATLAS))
  stop("Set HSCR_MR_ATLAS to the prepared fetal-gut RDS; see README.md")

CTD_PATH   <- "inst/ctd_elmentaite_fetal_gut.rds"
EXPECT_CT  <- 28L
EXPECT_GENE <- 25775L

## The atlas is expected as a list with a counts matrix (genes by cells, gene
## symbols as row names) and a per-cell annotation carrying the Level-1 label.
atlas <- readRDS(ATLAS)
if (!is.list(atlas) || is.null(atlas$counts) || is.null(atlas$level1class))
  stop("HSCR_MR_ATLAS must contain `counts` and `level1class`")
counts <- atlas$counts
annot  <- data.frame(level1class = as.character(atlas$level1class),
                     stringsAsFactors = FALSE)
if (is.null(rownames(counts)))
  stop("The counts matrix must carry gene symbols as row names")
if (ncol(counts) != nrow(annot))
  stop("Cell counts disagree between the matrix and the annotation")

## Genes with no expression carry no specificity and are dropped, as they are
## by EWCE's own preparation step.
counts <- counts[Matrix::rowSums(counts) > 0, , drop = FALSE]

tmp <- tempfile("ctd_")
dir.create(tmp)
generate_celltype_data(exp = counts, annotLevels = list(level1class = annot$level1class),
                       groupName = "fetal_gut", savePath = tmp,
                       no_cores = 1)
built <- list.files(tmp, pattern = "^ctd_.*\\.rda$", recursive = TRUE,
                    full.names = TRUE)
if (length(built) != 1L) stop("Expected exactly one cell-type data object")

env <- new.env(parent = emptyenv())
obj <- load(built, envir = env)
ctd <- env[[obj]]

sp <- ctd[[EWCE_LEVEL]]$specificity
if (ncol(sp) != EXPECT_CT || nrow(sp) != EXPECT_GENE)
  stop(sprintf("Cell-type data object is %d cell types by %d genes; the reported analysis used %d by %d",
               ncol(sp), nrow(sp), EXPECT_CT, EXPECT_GENE))

saveRDS(ctd, CTD_PATH)
message(sprintf("Wrote %s (%d cell types, %d genes, md5 %s)",
                CTD_PATH, ncol(sp), nrow(sp),
                unname(tools::md5sum(CTD_PATH))))
