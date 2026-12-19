# The IOBR results of all methods as one matrix:
# object `res`, rows = estimates, columns = people, file RNA_IOBR_estimation_matrix.Rda.
# Tables are joined by person and renamed with method suffixes: CIBERSORT rows end in "_CIBERSORT.x", its absolute mode in "_CIBERSORT_abs".
# Notes, also written into the README next to the file:
#   - xCell is left out: its table is empty because of an error in IOBR 2.2.4 with GSVA 2.0.0.
#     The corrected xCell is a separate rule (xcell_fixed_cohort).
#   - TIMER, ESTIMATE and IPS are left out (decided 2026-12-17): tumour-microenvironment methods not used
#     in this project. The matrix has the rows of the other 5 tables.
#   - input was linear CPM, not log(TPM + 1): IOBR's CIBERSORT expects linear values, and the library is 3'-tag;
#     quanTIseq and EPIC were run with tumor = FALSE (blood).
# Inputs:  the tables of the rules iobr_<method> (5 methods: cibersort, cibersort_abs, epic, quantiseq, mcpcounter)
# Outputs: RNA_IOBR_estimation_matrix.Rda, RNA_IOBR_estimation_matrix_README.txt
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
suppressPackageStartupMessages({library(dplyr)})
rule <- load_rule()
read_method <- function(name) {
  t <- read.csv(rule$input[[name]], colClasses = c(participant_id = "character"), check.names = FALSE)
  colnames(t)[colnames(t) == "participant_id"] <- "ID"
  t$ID <- as.character(t$ID)
  t
}
cibersort <- read_method("cibersort"); cibersort_abs <- read_method("cibersort_abs"); epic <- read_method("epic")
quantiseq <- read_method("quantiseq"); mcp   <- read_method("mcpcounter")

# ---- join the method tables by person (xcell, estimate, timer and ips left out) ----
tme_combine = cibersort %>%
  inner_join(., cibersort_abs, by = "ID") %>%
  inner_join(., epic,          by = "ID") %>%
  inner_join(., quantiseq,     by = "ID") %>%
  inner_join(., mcp,           by = "ID")

res = t(tme_combine[, 2:ncol(tme_combine)])
colnames(res) = tme_combine$ID
rownames(res) = gsub(".y", "_abs", fixed = TRUE, rownames(res))

# ---- checks before saving ----
joined <- list(cibersort, cibersort_abs, epic, quantiseq, mcp)
n_rows <- sum(sapply(joined, function(t) sum(colnames(t) != "ID")))
if (nrow(res) != n_rows) stop(sprintf("matrix has %d rows, the 5 joined tables have %d estimate columns: a table was lost or duplicated in the join", nrow(res), n_rows))
stopifnot(ncol(res) == nrow(cibersort), !anyDuplicated(rownames(res)), !anyDuplicated(colnames(res)), is.numeric(res), !anyNA(res))
cat(sprintf("matrix: %d estimates x %d people; missing values %d\n", nrow(res), ncol(res), sum(is.na(res))))
suffix <- sub(".*_", "", sub("\\.x$", "", rownames(res)))
cat("rows by ending of the name:", paste(sprintf("%s %d", names(table(suffix)), as.integer(table(suffix))), collapse = ", "), "\n")
cat("first row names:", paste(head(rownames(res), 3), collapse = ", "), "\n")
cat("last row names: ", paste(tail(rownames(res), 3), collapse = ", "), "\n")

file <- rule$output$matrix
save(res, file = file)

# ---- read the file back and compare with the tables it was made from ----
saved <- new.env(); load(file, envir = saved)
in_both <- setdiff(intersect(colnames(cibersort), colnames(cibersort_abs)), "ID")    # these get ".x" and "_abs"
tables <- list(cibersort = cibersort, cibersort_abs = cibersort_abs, epic = epic, quantiseq = quantiseq, mcp = mcp)
worst <- 0
for (name in names(tables)) {
  t <- tables[[name]]
  for (column in setdiff(colnames(t), "ID")) {
    row <- if (!column %in% in_both) column else if (name == "cibersort") paste0(column, ".x") else paste0(column, "_abs")
    worst <- max(worst, abs(saved$res[row, t$ID] - t[[column]]))
  }
}
cat(sprintf("read back: %d x %d; largest difference to the source tables %.3g (must be 0)\n", nrow(saved$res), ncol(saved$res), worst))
stopifnot(worst == 0)

image <- rule$params$image
writeLines(c(
  "RNA_IOBR_estimation_matrix.Rda - IOBR deconvolution of PBMC bulk RNA-seq (HPP), made by rules iobr_<method> and iobr_matrix of this pipeline.",
  sprintf("Object `res`: %d estimates (rows) x %d people (columns; participant_id). One matrix of all IOBR methods.", nrow(res), ncol(res)),
  sprintf("Made %s; container image %s; IOBR 2.2.4.", format(Sys.time(), "%Y-%m-%d %H:%M"), image),
  "People: the kept people after QC and the sex/identity checks (one sample per person; QC failures and outliers removed).",
  "Input: linear CPM of all genes with a count (UMI counts / library size), gene symbols. Not log(TPM + 1): IOBR's CIBERSORT expects linear values.",
  "Methods: cibersort and cibersort_abs (perm = 200), epic and quantiseq (tumor = FALSE), mcpcounter.",
  "TIMER, ESTIMATE and IPS are NOT included: they were left out (2026-12-17) because they are tumour-microenvironment methods not used in this project.",
  "Row names: CIBERSORT rows end in _CIBERSORT.x, absolute mode in _CIBERSORT_abs.",
  "xCell is NOT included. With IOBR 2.2.4 and GSVA 2.0.0, IOBR calls gsvaParam() where xCell needs ssGSEA without normalisation; the xCell scores come out tiny (95th percentile of the main cell types below 0.0001) and carry no information (checked against blood counts, age, sex and chemistry).",
  "Known limits (from the deconvolution checks): agreement with measured blood counts is weak for every method (Spearman 0.2-0.34 for the monocyte share);",
  "  single CIBERSORT T-cell subtypes differ strongly between the two library chemistries (regulatory T cells: 1.9 SD) and should not be compared across them;",
  "  timer, estimate and ips are tumour methods and have no meaning for healthy blood."),
  rule$output$readme)
cat(sprintf("saved %s (%.1f MB) and %s\nDONE\n", file, file.size(file) / 1e6, rule$output$readme))
