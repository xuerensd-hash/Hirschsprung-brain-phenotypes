# Genetic liability to Hirschsprung disease and brain-related phenotypes

Analysis code for the accompanying Mendelian randomisation study, including
regional colocalisation and fetal-gut cell-type enrichment.

## Contents

```text
config.R                              analysis settings and paths
run_all.R                             analysis entry point
renv.lock                             locked package versions
THIRD_PARTY_NOTICES.md                sources and terms for included reference files
R/00_helpers.R                        allele, build, proxy and symbol functions
R/01_instruments_and_harmonisation.R  instrument selection and harmonisation
R/02_mendelian_randomisation.R        MR, sensitivity, locus removal, power
R/03_colocalisation.R                 regional and post hoc colocalisation
R/04_cell_type_enrichment.R           cell-type enrichment and gene-size control
R/05_figures.R                        main figures
R/06_build_ctd.R                      builds the cell-type reference object
inst/datasets.csv                     input and comparison provenance
inst/hscr23_panel.csv                 PanelApp gene set, both builds
inst/outputs.csv                      output-to-manuscript mapping
inst/symbol_to_ensembl_map.csv        gene-identifier map for the control network
```

## Data

GWAS summary statistics are not included. `inst/datasets.csv` records the source,
genome build, identifier type, sample size, assumed population prevalence,
effect-allele-frequency availability and a provider or publication link. Data
must be obtained from the original providers and used under their terms.

The filenames in the manifest are the local analysis names. Keep the provider's
original filename and checksum in the local data record before renaming a file.
The ADHD and tic-disorder rows include provider checksums.

The cited sources do not share a native schema, so every input is read through
one function and returned in a common one:

```text
rsid, chr, pos, ea, oa, eaf, beta, se, pval, n
```

The native column names, the effect scale (beta or odds ratio) and the reader
each file needs are recorded per dataset in `inst/datasets.csv`, in the columns
`col_snp` to `col_n`, `effect_type` and `reader`. Odds ratios are converted to
the log scale on reading. Where a PGC file reports A1 frequency separately in
cases and controls, the pipeline calculates the sample-size-weighted frequency
from its `Nca` and `Nco` columns. `eaf` is otherwise retained only where the
source reports it. The paralytic-syndromes dataset uses chromosome-position-
allele identifiers and is matched after GRCh37-to-GRCh38 conversion with the
UCSC chain file, on chromosome, position and unordered allele pair.

The exposure GWAS comprised 170 Hirschsprung disease cases and 4,717 controls of
European ancestry. The public summary-statistics file used here contains no
chromosome-X variants. The 1000 Genomes European panel was used for clumping,
proxy search and signed linkage disequilibrium. The fetal-gut cell-type reference
is built from Elmentaite et al. (2021) by `R/06_build_ctd.R`, which checks its
dimensions and reports its checksum.

## Software

R 4.4.1 and PLINK 1.9, with TwoSampleMR, ieugwasr, MRPRESSO, mr.raps, coloc,
susieR, EWCE, ewceData, orthogene, rtracklayer, GenomicRanges, IRanges,
S4Vectors, Matrix and data.table. `renv.lock` records the analysis environment
against R 4.4.1 and Bioconductor 3.19; `sessionInfo.txt` is written to the output
directory by each run.

```r
renv::restore()
```

## Running

```sh
export HSCR_MR_GWAS=/path/to/gwas
export HSCR_MR_REF=/path/to/1000G_EUR   # prefix or directory
export HSCR_MR_CHAIN=/path/to/hg19ToHg38.over.chain
export HSCR_MR_OUT=/path/to/output
Rscript run_all.R
```

PLINK is taken from `HSCR_MR_PLINK` and then from the `PATH`.

`HSCR_MR_REF` may be either the PLINK fileset prefix (`.../EUR`, alongside
`EUR.bed`, `EUR.bim` and `EUR.fam`) or the directory holding them.

`R/06_build_ctd.R` is run once beforehand. `HSCR_MR_ATLAS` must point to a
prepared RDS list containing a genes-by-cells matrix named `counts` and a
matching Level-1 annotation vector named `level1class`. `R/05_figures.R` is a
drawing routine and is run separately.
`inst/outputs.csv` maps each result file to the table or figure it supports.

## Main settings

Instruments were selected at *P* < 5 × 10⁻⁶ and clumped at r² < 0.001 within
10 Mb. Where an instrument was absent from an outcome file, the highest
r-squared proxy at r² ≥ 0.8 within ±250 kb was admitted if it was present in
both the exposure and the outcome data, had not been used for another index
variant and was not already matched directly; it was analysed with its own
exposure and outcome associations. The retained set was not re-clumped after
proxy substitution. The paralytic-syndromes file carries no rsID, so no proxy
can be looked up in it and that outcome is analysed exact-only.

The primary estimator was `TwoSampleMR::mr_ivw`, with its correction for
under-dispersion, reported alongside weighted median, MR-Egger, MR-PRESSO and
MR-RAPS. The threshold across the 12 outcomes was 0.05/12; the 10
phenotype-matched external comparisons carried 0.05/10.

Binary-outcome estimates are per unit increase in the log-odds of genetic
liability to Hirschsprung disease. Quantitative outcomes remain on their
original scales; figures use separate axes for the two effect scales.

Locus-informed removal and colocalisation used the Genomics England PanelApp
Familial Hirschsprung Disease panel (ID 63, v1.11, accessed 2026-07-29): 23
Green- and Amber-tier genes, with the nested eight Green-tier genes as an
evidence-tier sensitivity analysis rather than an independent replication.

Directionality testing uses assumed population prevalences, not the case
fractions of the study samples; outcomes whose files carry no effect-allele
frequency are reported as not estimable. The chromosome 1 colocalisation is
labelled post hoc throughout.

## Relationship to the reported results

This deposit is the reviewed version of the code. Two corrections were made
after the reported analyses had been run. Effect-allele frequencies for files
that report case and control frequencies separately are now the
sample-size-weighted value rather than the case frequency, and variants
carrying a duplicated rsID are now removed when a file is read rather than
during harmonisation. Neither change affects the inverse-variance-weighted
estimates, MR-PRESSO, colocalisation or the cell-type enrichment, which do not
use effect-allele frequency. Directionality testing does use it, so the
Steiger results may differ slightly from the values reported in the article.

## Licence

MIT. Third-party data remain subject to their original licences and access
conditions.
