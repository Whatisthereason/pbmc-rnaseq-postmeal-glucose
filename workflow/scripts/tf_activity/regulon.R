# Gene scaling over the whole RNA cohort and the signed regulon VIPER scores, as in the co-author's earlier analysis.
# A gene enters the scoring background if its SD exceeds minimum_gene_sd in both expression variants; a TF is
# scored if it keeps >= min_targets non-conflicting targets in that background. Thresholds are never relaxed.
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "tf_activity.R"))
rule <- load_rule()
min_sd <- as.numeric(rule$params$minimum_gene_sd); min_targets <- as.numeric(rule$params$min_targets)
confidence_levels <- strsplit(rule$params$confidence_levels, ",")[[1]]
low_coverage <- as.numeric(rule$params$low_coverage_fraction)
rna <- read_rna_index(rule$input$gene_qc, rule$input$sample_qc)
genes <- rna$genes; samples <- rna$people          # one RNA sample per person: the sample is the person
ng <- length(genes); ns <- length(samples)
stopifnot(ns >= 3L)
row_stats <- function(x) {
  # Work in row chunks; avoid a second full centred expression matrix.
  mu <- rowMeans(x); sdv <- numeric(nrow(x))
  for (start in seq.int(1L, nrow(x), by=256L)) {
    ii <- seq.int(start, min(start+255L, nrow(x)))
    centred <- x[ii,,drop=FALSE] - mu[ii]
    sdv[ii] <- sqrt(rowSums(centred^2)/(ncol(x)-1L))
  }
  list(mean=mu, sd=sdv)
}
stats <- list()
for (variant in c("original", "batch_adjusted")) {
  x <- read_expression(rule$input[[variant]], genes, samples); stats[[variant]] <- row_stats(x); rm(x); gc()
}
usable <- stats$original$sd > min_sd & stats$batch_adjusted$sd > min_sd
if (sum(usable) < min_targets) stop("Insufficient nonconstant background genes")
scaling <- data.frame(gene=genes, gene_order=seq_along(genes)-1L,
  original_mean=stats$original$mean, original_sd=stats$original$sd,
  batch_adjusted_mean=stats$batch_adjusted$mean, batch_adjusted_sd=stats$batch_adjusted$sd,
  common_background=usable, check.names=FALSE)
arrow::write_csv_arrow(scaling, rule$output$scaling)

resource <- read_csv_typed(rule$input$snapshot, c("tf", "target", "confidence"), "mor")
selected <- resource[resource$confidence %in% confidence_levels,,drop=FALSE]
if (!nrow(selected)) stop("No interactions at the fixed confidence levels")
# Identical signed edges count once; an edge listed with both signs is excluded.
key <- paste(selected$tf, selected$target, sep="\t")
groups <- split(seq_len(nrow(selected)), key)
edge_rows <- lapply(groups, function(ii) {
  d <- selected[ii,,drop=FALSE]
  signs <- unique(d$mor)
  data.frame(tf=d$tf[1], target=d$target[1], mor=if(length(signs)==1L) signs else NA_real_,
    confidence=paste(sort(unique(d$confidence)), collapse=";"), source_rows=nrow(d),
    conflicting_signs=length(signs)>1L, stringsAsFactors=FALSE)
})
edges <- do.call(rbind, edge_rows); rownames(edges) <- NULL
edges <- edges[order(edges$tf, edges$target),]
edges$in_retained_expression <- edges$target %in% genes
edges$in_common_background <- edges$target %in% genes[usable]
edges$usable_target <- !edges$conflicting_signs & edges$in_common_background
tfs <- sort(unique(edges$tf))
coverage <- do.call(rbind, lapply(tfs, function(tf) {
  d <- edges[edges$tf==tf,,drop=FALSE]
  clean <- !d$conflicting_signs
  n_available <- sum(d$usable_target)
  fraction <- if(sum(clean)>0) n_available/sum(clean) else NA_real_
  data.frame(tf=tf, resource_targets=nrow(d), conflicting_targets=sum(!clean),
    nonconflicting_targets=sum(clean), targets_in_retained_expression=sum(clean & d$in_retained_expression),
    targets_in_common_background=n_available,
    targets_positive=sum(d$usable_target & d$mor==1, na.rm=TRUE),
    targets_negative=sum(d$usable_target & d$mor==-1, na.rm=TRUE),
    confidence_AB_targets_available=sum(d$usable_target & grepl("(^|;)[AB](;|$)", d$confidence)),
    retained_target_fraction=fraction, low_coverage_review=is.finite(fraction) && fraction < low_coverage,
    regulator_gene_in_background=tf %in% genes[usable],
    eligible=n_available>=min_targets,
    status=if(n_available>=min_targets) "scored" else "below_minimum_targets")
}))
eligible <- as.character(coverage$tf[coverage$eligible])
edges$used_for_scoring <- edges$usable_target & edges$tf %in% eligible
arrow::write_csv_arrow(coverage, rule$output$coverage)
arrow::write_csv_arrow(edges, rule$output$audit)
if (!length(eligible)) stop("No regulator meets the fixed minimum target count; inspect coverage. No threshold was relaxed.")
cat("genes:", ng, "| samples:", ns, "| common background genes:", sum(usable), "| excluded (SD):", sum(!usable), "\n")
cat("resource rows:", nrow(resource), "| selected rows (", paste(confidence_levels, collapse=","), "):", nrow(selected),
    "| unique edges:", nrow(edges), "| conflicting edges excluded:", sum(edges$conflicting_signs),
    "| same-sign duplicate rows collapsed:", sum(edges$source_rows-1L), "\n")
cat("TFs:", nrow(coverage), "| scored:", length(eligible), "| below", min_targets, "targets:", sum(!coverage$eligible),
    "| scored with low coverage (review only):", sum(coverage$low_coverage_review & coverage$eligible), "\n")
