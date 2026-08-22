## Runs the analysis in order. Each script writes its own tables to DIR_OUT
## and can be run on its own once the preceding outputs exist.
##
## R/06_build_ctd.R is run once beforehand to create the cell-type reference.
## R/05_figures.R is a drawing routine and is run separately.

source("config.R")

scripts <- c(
  "R/01_instruments_and_harmonisation.R",
  "R/02_mendelian_randomisation.R",
  "R/03_colocalisation.R",
  "R/04_cell_type_enrichment.R")

dir.create(DIR_OUT, showWarnings = FALSE, recursive = TRUE)

for (s in scripts) {
  message("== ", s)
  source(s, echo = FALSE)
}

writeLines(capture.output(sessionInfo()),
           file.path(DIR_OUT, "sessionInfo.txt"))
