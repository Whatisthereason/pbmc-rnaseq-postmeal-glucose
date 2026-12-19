# xCell with the corrected first step (ssGSEA without normalisation). Why: IOBR 2.2.4 with GSVA 2.0.0 calls gsvaParam() where xCell needs ssGSEA
# without normalisation; the xCell table of rule iobr_xcell is empty. Here xCell is
# recomputed with the corrected first step and IOBR's own remaining xCell steps (transformScores, spillOver),
# exactly as in the test that found the cause.
# Two rules run this script:
#   xcell_fixed_regress  every step-th kept person, as that test. Must reproduce it:
#                        Spearman with CIBERSORT +0.90 / +0.41 / +0.06 (mono / CD8 / NK)
#   xcell_fixed_cohort   the people of the M0/M1/M2 runs (the rule gives their fold file as input `folds`)
# Output: xCell scores (participant_id + the xCell cell types; stays in the TRE), provenance. Prints aggregates only.
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
suppressPackageStartupMessages({library(arrow); library(IOBR); library(GSVA)})
rule <- load_rule()
mode <- if (is.null(rule$input$folds)) "regress" else "cohort"
xd               <- getFromNamespace("load_data", "IOBR")("xCell.data")
transform_scores <- getFromNamespace("transformScores", "IOBR")
spill_over       <- getFromNamespace("spillOver", "IOBR")
t0 <- Sys.time()
raw    <- as.data.frame(read_csv_arrow(rule$input$raw_counts))   # genes x people
people <- read.csv(rule$input$analysable, colClasses = c(participant_id = "character"))
keep   <- read.csv(rule$input$keep, colClasses = c(participant_id = "character", keep = "logical"))
stopifnot(is.character(raw$gene), is.numeric(people$library_size))
kept  <- as.character(keep$participant_id[keep$keep])
genes <- as.character(raw$gene)
m <- as.matrix(raw[, intersect(kept, colnames(raw))]); rm(raw)
nz <- rowSums(m) > 0                                    # over all kept people, as in the xCell test
m <- rowsum(m[nz, , drop = FALSE], genes[nz])
if (mode == "regress") {
  m <- m[, seq(1, ncol(m), by = as.integer(rule$params$step))]
} else {
  ids <- unique(read.csv(rule$input$folds, colClasses = "character")$participant_id)
  stopifnot(length(ids) == as.integer(rule$params$n_people), all(ids %in% colnames(m)))
  m <- m[, ids]
}
lib <- setNames(as.numeric(people$library_size), as.character(people$participant_id))[colnames(m)]
stopifnot(!anyNA(lib), all(lib > 0))
cpm <- sweep(m, 2, lib / 1e6, "/")
shared <- intersect(rownames(cpm), xd$genes)
ranked <- apply(cpm[shared, ], 2, rank)                 # xCell works on the rank of each gene within a person
ids <- colnames(ranked)
colnames(ranked) <- sprintf("P%04d", seq_along(ids))
cat(sprintf("mode %s | people %d | genes shared with xCell %d | signatures %d | GSVA %s | IOBR %s\n", mode, ncol(ranked),
            length(shared), length(xd$signatures), packageVersion("GSVA"), packageVersion("IOBR")))
scores <- gsva(ssgseaParam(exprData = ranked, geneSets = xd$signatures, minSize = 1, maxSize = Inf,
                           alpha = 0.25, normalize = FALSE), verbose = FALSE)
cat(sprintf("first-step scores: min %.3g, median %.3g, max %.3g\n", min(scores), median(scores), max(scores)))
# ---- IOBR's remaining xCell steps (transformScores, spillOver) ----
scores <- scores - apply(scores, 1, min)
cell_types <- unlist(strsplit(rownames(scores), "%"))
cell_types <- cell_types[seq(1, length(cell_types), 3)]
agg <- stats::aggregate(scores ~ cell_types, FUN = mean)
rownames(agg) <- agg[, 1]
res <- spill_over(transform_scores(agg[, -1], xd$spill$fv, TRUE), xd$spill$K, 0.5)   # cell types x people
stopifnot(identical(colnames(res), colnames(ranked)), all(is.finite(res)))
out <- data.frame(participant_id = ids, t(res), check.names = FALSE)
# ---- agreement with IOBR CIBERSORT, same people ----
cib <- read.csv(rule$input$iobr_cibersort, colClasses = c(participant_id = "character"), check.names = FALSE)
rownames(cib) <- as.character(cib$participant_id); cib <- cib[ids, ]
ref <- list("Monocytes" = cib$Monocytes_CIBERSORT, "CD8+ T-cells" = cib$T_cells_CD8_CIBERSORT,
            "NK cells" = cib$NK_cells_resting_CIBERSORT + cib$NK_cells_activated_CIBERSORT)
rho <- sapply(names(ref), function(k) cor(out[[k]], ref[[k]], method = "spearman"))
for (k in names(ref)) cat(sprintf("   xCell %-13s median %.4g | zero in %5.1f %% | Spearman with CIBERSORT %+.3f\n",
                                  k, median(out[[k]]), 100 * mean(out[[k]] == 0), rho[[k]]))
if (mode == "regress") {
  expected <- as.numeric(strsplit(rule$params$rho_regress, ",")[[1]])
  ok <- all(abs(rho - expected) < as.numeric(rule$params$tolerance))
  cat(sprintf("regression check against the earlier run (%s):", paste(sprintf("%+.2f", expected), collapse = " / ")), if (ok) "PASS" else "FAIL", "\n")
}
# ---- save; read back and compare ----
# The original wrote into a new time-stamped folder and refused an existing one; here the runner decides:
# it reruns this rule only when an output is missing or older than an input, the script or the rule.
file <- rule$output$scores
write.csv(out, file, row.names = FALSE)
back <- read.csv(file, check.names = FALSE, colClasses = c("character", rep("numeric", ncol(out) - 1)))
diff <- max(abs(as.matrix(back[, -1]) - as.matrix(out[, -1])))
stopifnot(identical(dim(back), dim(out)), identical(back$participant_id, out$participant_id), diff < 1e-9)
inputs <- unlist(rule$input[names(rule$input) != "code"])
writeLines(c(paste("mode:", mode), paste("people:", nrow(out), "| cell types:", ncol(out) - 1),
             paste("GSVA", packageVersion("GSVA"), "| IOBR", packageVersion("IOBR"), "|", R.version.string),
             paste("inputs md5:", paste(names(tools::md5sum(inputs)), tools::md5sum(inputs), sep = "=", collapse = " ")),
             paste("code md5:", tools::md5sum(rule$input$code))), rule$output$provenance)
cat(sprintf("saved %s: %d x %d, %d bytes; read back, largest difference %.2g | %.1f min\nDONE\n", file, nrow(out),
            ncol(out), file.size(file), diff, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
