# Batch-adjusted vs unadjusted network: gene-set overlaps of their modules, best Jaccard matches in both directions
# (reciprocal or not) and adjusted Rand index, as in the co-author's earlier analysis.
# Labels are local to each network: modules are matched by shared genes, never by equal numbers.
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "wgcna.R"))
options(stringsAsFactors = FALSE, warn = 1)
rule <- load_rule()

genes <- read_text_table(rule$input$gene_modules)
a <- as.integer(genes$original_module)
b <- as.integer(genes$batch_adjusted_module)
if (anyNA(a) || anyNA(b) || any(a < 0L) || any(b < 0L)) stop("module labels must be non-negative integers")

overlaps <- list()
for (left in sort(unique(a[a != 0L]))) for (right in sort(unique(b[b != 0L]))) {
  overlap <- sum(a == left & b == right)
  if (!overlap) next
  left_size <- sum(a == left)
  right_size <- sum(b == right)
  overlaps[[length(overlaps) + 1L]] <- data.frame(original_module = left, batch_adjusted_module = right,
      original_genes = left_size, batch_adjusted_genes = right_size, overlap_genes = overlap,
      jaccard = overlap / (left_size + right_size - overlap), original_fraction = overlap / left_size,
      batch_adjusted_fraction = overlap / right_size)
}
overlaps <- if (length(overlaps)) do.call(rbind, overlaps) else data.frame(original_module = integer(),
    batch_adjusted_module = integer(), original_genes = integer(), batch_adjusted_genes = integer(),
    overlap_genes = integer(), jaccard = numeric(), original_fraction = numeric(), batch_adjusted_fraction = numeric())

# Best match of each non-grey module: highest Jaccard, then largest overlap, then lowest label.
best <- function(left_labels, right_labels) {
  result <- list()
  for (left in sort(unique(left_labels[left_labels != 0L]))) {
    candidates <- sort(unique(right_labels[left_labels == left & right_labels != 0L]))
    left_size <- sum(left_labels == left)
    if (!length(candidates)) {
      result[[as.character(left)]] <- list(target = NA_integer_, overlap = 0L, source_size = left_size, target_size = 0L, jaccard = 0)
      next
    }
    overlap <- vapply(candidates, function(right) sum(left_labels == left & right_labels == right), integer(1))
    right_size <- vapply(candidates, function(right) sum(right_labels == right), integer(1))
    score <- overlap / (left_size + right_size - overlap)
    winner <- order(-score, -overlap, candidates)[1L]
    result[[as.character(left)]] <- list(target = candidates[winner], overlap = overlap[winner], source_size = left_size,
                                        target_size = right_size[winner], jaccard = score[winner])
  }
  result
}
forward <- best(a, b)
reverse <- best(b, a)
matches <- list()
for (variant in c("original", "batch_adjusted")) {
  direction <- if (variant == "original") forward else reverse
  opposite <- if (variant == "original") reverse else forward
  for (label in names(direction)) {
    record <- direction[[label]]
    counterpart <- if (!is.na(record$target)) opposite[[as.character(record$target)]] else NULL
    matches[[length(matches) + 1L]] <- data.frame(source_variant = variant, source_module = as.integer(label),
        target_module = record$target, source_genes = record$source_size, target_genes = record$target_size,
        overlap_genes = record$overlap, jaccard = record$jaccard, source_fraction = record$overlap / record$source_size,
        target_fraction = if (record$target_size) record$overlap / record$target_size else NA_real_,
        reciprocal_best = !is.null(counterpart) && !is.na(counterpart$target) && counterpart$target == as.integer(label))
  }
}
matches <- if (length(matches)) do.call(rbind, matches) else data.frame(source_variant = character(),
    source_module = integer(), target_module = integer(), source_genes = integer(), target_genes = integer(),
    overlap_genes = integer(), jaccard = numeric(), source_fraction = numeric(), target_fraction = numeric(),
    reciprocal_best = logical())

adjusted_rand <- function(left, right) {
  n <- length(left)
  if (n < 2L) return(NA_real_)
  choose2 <- function(x) x * (x - 1) / 2
  table <- table(left, right)
  observed <- sum(choose2(table))
  left_pairs <- sum(choose2(rowSums(table)))
  right_pairs <- sum(choose2(colSums(table)))
  expected <- left_pairs * right_pairs / choose2(n)
  denominator <- (left_pairs + right_pairs) / 2 - expected
  if (abs(denominator) < 1e-12) return(1)
  (observed - expected) / denominator
}
both <- a != 0L & b != 0L
ari <- data.frame(ARI_all_genes_including_grey = adjusted_rand(a, b), ARI_assigned_in_both = adjusted_rand(a[both], b[both]),
                  genes_assigned_in_both = sum(both),
                  reciprocal_best_pairs = sum(matches$source_variant == "original" & matches$reciprocal_best))
print(ari, row.names = FALSE)
write_csv(overlaps, rule$output$overlaps)
write_csv(matches, rule$output$matches)
write_csv(ari, rule$output$ari)
