# ABIS deconvolution (Monaco et al. 2019, Cell Reports) via immunedeconv.
# ABIS was built from RNA-seq of sorted immune cells from PBMC, so it fits our sample type.
# Expression scale: CPM = count / library size (all genes, as in QC) x 1e6. For 3'-tag RNA-seq this
# replaces TPM, because the number of reads does not depend on gene length.
# Inputs:  raw counts of ALL genes (the gene filter of the expression module is for DE and removes
#          low-expressed markers of rare cell types), analysable samples, kept people
# Output:  one row per kept person, one column per ABIS cell type. Prints summaries only.
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
suppressPackageStartupMessages({library(arrow); library(immunedeconv)})
rule <- load_rule()
cat("immunedeconv", format(packageVersion("immunedeconv")), "| arrow", format(packageVersion("arrow")), "\n")

raw    <- as.data.frame(read_csv_arrow(rule$input$raw_counts))   # genes x people
people <- read.csv(rule$input$analysable, colClasses = c(participant_id = "character"))
keep   <- read.csv(rule$input$keep, colClasses = c(participant_id = "character", keep = "logical"))
stopifnot(is.character(raw$gene), is.numeric(people$library_size))
kept <- as.character(keep$participant_id[keep$keep])

genes <- as.character(raw$gene)
m <- as.matrix(raw[, intersect(kept, colnames(raw))])
rm(raw)
nz <- rowSums(m) > 0
m <- rowsum(m[nz, , drop = FALSE], genes[nz])   # genes with any count; duplicate names summed
cat("genes with counts:", nrow(m), "| duplicate gene names merged:", sum(nz) - nrow(m), "\n")
lib <- setNames(as.numeric(people$library_size), as.character(people$participant_id))[colnames(m)]
cpm <- sweep(m, 2, lib / 1e6, "/")
cat("matrix for ABIS (genes x people):", dim(cpm), "\n")

res <- deconvolute(cpm, "abis")              # rows: cell types, columns: people
cell <- res$cell_type
out <- as.data.frame(t(as.matrix(res[, -1])))
colnames(out) <- cell
out$participant_id <- rownames(out)
cat("ABIS cell types:", length(cell), "\n")
smry <- t(sapply(cell, function(k) c(median = median(out[[k]]), share_negative = mean(out[[k]] < 0))))
print(round(smry, 2))
tot <- rowSums(as.matrix(out[, cell]))
cat("sum over all ABIS cell types per person: median", round(median(tot), 1),
    "| 10th-90th pct", round(quantile(tot, c(0.1, 0.9)), 1), "(ABIS estimates % of PBMC, unconstrained)\n")
write_csv_arrow(out, rule$output$fractions)    # CSV with every digit (write.csv keeps 15)
cat("saved", rule$output$fractions, dim(out), "\n")
