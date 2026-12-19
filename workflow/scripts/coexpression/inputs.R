# Network inputs: our normalised expression of the kept people on a log2 scale, the same matrix with sequencing
# batch removed (protecting the configured biological covariates), and WGCNA's flag-only gene/sample check of both.
# As in the co-author's earlier analysis, except that its selection of one sample per person and its edgeR TMM
# log-CPM are replaced by our matrix (one sample per person, DESeq2 size factors).
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "wgcna.R"))
options(stringsAsFactors = FALSE, warn = 1)
rule <- load_rule()
p <- rule$params

counts <- read_people_matrix(rule$input$counts)
keep <- read_text_table(rule$input$keep)
size <- read_text_table(rule$input$size_factors)
people <- read_text_table(rule$input$analysable)
stopifnot(all(c("participant_id", "keep") %in% names(keep)), all(keep$keep %in% c("True", "False")),
          all(c("participant_id", "size_factor") %in% names(size)), "participant_id" %in% names(people),
          setequal(keep$participant_id, rownames(counts)))
kept <- keep$participant_id[keep$keep == "True"]
if (!setequal(kept, size$participant_id)) stop("size factors are not those of the kept people")
counts <- counts[kept, , drop = FALSE]
if (any(counts < 0) || any(counts != floor(counts))) stop("counts must be non-negative integers")
sf <- as.numeric(size$size_factor[match(kept, size$participant_id)])
original <- log2(counts / sf + 1)   # as our expression module's PCA input: log2(normalised count + 1)
meta <- people[match(kept, people$participant_id), , drop = FALSE]
cat("people x genes:", nrow(original), "x", ncol(original), "| batches:", length(unique(meta$batch)), "\n")

# Design: protected covariates (treatment-coded; a constant one is omitted) plus sum-to-zero batch contrasts.
batch <- factor(meta$batch, levels = sort(unique(meta$batch)))
if (anyNA(batch) || nlevels(batch) < 2L) stop("batch must be complete with at least two levels")
contrasts(batch) <- contr.sum(nlevels(batch))
batch_design <- model.matrix(~ batch)[, -1L, drop = FALSE]
protected <- matrix(1, nrow = nrow(meta), ncol = 1L, dimnames = list(NULL, "Intercept"))
categorical <- strsplit(p$protected_categorical, ",")[[1]]   # "" (empty list) gives none
numeric_fields <- strsplit(p$protected_numeric, ",")[[1]]
for (field in categorical) {
  values <- meta[[field]]
  if (is.null(values) || anyNA(values) || any(!nzchar(trimws(values)))) stop("protected covariate incomplete: ", field)
  levels <- sort(unique(values))
  cat("protected", field, ":", length(levels), "level(s)", if (length(levels) == 1L) "(constant, omitted)" else "", "\n")
  if (length(levels) > 1L) {
    f <- factor(values, levels = levels)
    contrasts(f) <- contr.treatment(length(levels))
    protected <- cbind(protected, model.matrix(~ f)[, -1L, drop = FALSE])
  }
}
for (field in numeric_fields) {
  values <- as.numeric(meta[[field]])
  if (any(!is.finite(values))) stop("protected covariate incomplete: ", field)
  if (sd(values) > 0) protected <- cbind(protected, (values - mean(values)) / sd(values))
}
full <- cbind(protected, batch_design)
tolerance <- as.numeric(p$design_qr_tolerance)
condition <- if (qr(full, tol = tolerance)$rank == ncol(full)) kappa(full, exact = TRUE) else Inf
cat("design: columns", ncol(full), "| rank", qr(full, tol = tolerance)$rank, "| residual df", nrow(full) - ncol(full),
    "| condition number", signif(condition, 4), "\n")
if (qr(protected, tol = tolerance)$rank < ncol(protected) || !is.finite(condition) || nrow(full) <= ncol(full) ||
    condition > as.numeric(p$max_design_condition_number)) stop("batch and protected design is not estimable")

# limma works on genes x samples
adjusted <- t(limma::removeBatchEffect(t(original), batch = batch, design = protected))
if (!identical(dimnames(adjusted), dimnames(original)) || any(!is.finite(adjusted))) stop("batch adjustment changed the matrix")

# Flags only: nobody and no gene is removed here; the network rules stop if anything is flagged.
gene_qc <- data.frame(gene = colnames(original))
sample_qc <- data.frame(participant_id = rownames(original))
for (variant in c("original", "batch_adjusted")) {
  x <- if (variant == "original") original else adjusted
  checked <- WGCNA::goodSamplesGenes(x, verbose = 1)
  variance <- colSums(sweep(x, 2L, colMeans(x))^2) / (nrow(x) - 1L)
  gene_qc[[paste0(variant, "_good")]] <- checked$goodGenes
  gene_qc[[paste0(variant, "_variance")]] <- unname(variance)
  gene_qc[[paste0(variant, "_exact_zero_variance")]] <- unname(variance == 0)
  sample_qc[[paste0(variant, "_good")]] <- checked$goodSamples
  cat(variant, ": genes flagged", sum(!checked$goodGenes), "| people flagged", sum(!checked$goodSamples), "\n")
}
gene_qc$common_good <- gene_qc$original_good & gene_qc$batch_adjusted_good
sample_qc$common_good <- sample_qc$original_good & sample_qc$batch_adjusted_good

write_csv(people_frame(original), rule$output$expression)
write_csv(people_frame(adjusted), rule$output$adjusted)
write_csv(gene_qc, rule$output$gene_qc)
write_csv(sample_qc, rule$output$sample_qc)
