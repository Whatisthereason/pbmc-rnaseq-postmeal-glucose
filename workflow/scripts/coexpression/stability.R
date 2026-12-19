# Internal stability and held-out-batch preservation of a reference network, with the reference's power, settings and
# gene blocks frozen, as in the co-author's earlier analysis.
#  - participant subsamples: rebuild on participant_fraction of each batch (seed validation_seed + run);
#  - batch folds: whole batches in batch_folds folds balanced by size; rebuild on the training folds
#    (seed validation_seed + batch_fold_seed_offset + fold) and test preservation of the training modules in the held-out fold
#    (WGCNA modulePreservation on the unadjusted matrix centred within each batch, separately in each split);
#  - alternate_block_rebuilds rebuilds with other gene blocks (seed validation_seed + alternate_seed_offset + run; blockwise reference only);
#  - within-batch coherence of each reference module (seed validation_seed + coherence_seed_offset + module).
# Run once per reference: the blockwise network and the single-block network (which reuses
# the subsets and seeds of the blockwise run: the same functions and seeds give the same subsets here).
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "wgcna.R"))
options(stringsAsFactors = FALSE, warn = 1)

batch_folds <- function(batch, n_folds, seed) {
  groups <- split(seq_along(batch), as.character(batch))
  if (length(groups) < n_folds) stop("more batch folds than batches")
  set.seed(seed)
  sizes <- lengths(groups)
  order_index <- order(-sizes, stats::runif(length(sizes)))  # random tie order, fixed in advance
  loads <- integer(n_folds)
  assigned <- integer(length(groups))
  for (index in order_index) {
    fold <- which.min(loads)
    assigned[index] <- fold
    loads[fold] <- loads[fold] + sizes[index]
  }
  data.frame(batch = names(groups), samples = as.integer(sizes), fold = assigned, row.names = NULL)
}

subsample <- function(batch, fraction, seed) {
  set.seed(seed)
  groups <- split(seq_along(batch), as.character(batch))
  chosen <- lapply(groups, function(indices) indices[sample.int(length(indices), size = max(1L, floor(length(indices) * fraction)))])
  sort(as.integer(unlist(chosen, use.names = FALSE)))
}

# ARI on the reference's assigned genes; candidate grey counts as one category.
ari <- function(reference, candidate) {
  keep <- reference != 0L
  reference <- as.character(reference[keep])
  candidate <- as.character(candidate[keep])
  if (length(reference) < 2L || length(unique(reference)) < 2L || !any(candidate != "0")) return(NA_real_)
  cross <- table(reference, candidate)
  pairs <- function(x) sum(x * (x - 1) / 2)
  total <- length(reference) * (length(reference) - 1) / 2
  row_pairs <- pairs(rowSums(cross))
  column_pairs <- pairs(colSums(cross))
  expected <- row_pairs * column_pairs / total
  denominator <- (row_pairs + column_pairs) / 2 - expected
  if (!is.finite(denominator) || abs(denominator) < 1e-12) return(NA_real_)
  (pairs(cross) - expected) / denominator
}

# Best-Jaccard candidate of each reference module (ties: lowest label), reciprocity, and tie flags (single-block reference).
module_matches <- function(reference, candidate, run_id, kind) {
  ref_levels <- sort(unique(as.integer(reference[reference != 0L])))
  test_levels <- sort(unique(as.integer(candidate[candidate != 0L])))
  if (!length(ref_levels)) return(NULL)
  ref_sizes <- vapply(ref_levels, function(x) sum(reference == x), integer(1))
  test_sizes <- vapply(test_levels, function(x) sum(candidate == x), integer(1))
  if (length(test_levels)) {
    intersections <- outer(ref_levels, test_levels, Vectorize(function(r, t) sum(reference == r & candidate == t)))
    jaccard <- intersections / (outer(ref_sizes, test_sizes, "+") - intersections)
    reverse <- apply(jaccard, 2L, which.max)
  }
  rows <- lapply(seq_along(ref_levels), function(i) {
    j <- if (length(test_levels)) which.max(jaccard[i, ]) else NA_integer_
    found <- !is.na(j) && intersections[i, j] > 0L
    overlap <- if (found) intersections[i, j] else 0L
    reciprocal <- found && reverse[j] == i
    best_tie <- found && sum(abs(jaccard[i, ] - max(jaccard[i, ])) <= 1e-12) > 1L
    reverse_tie <- found && sum(abs(jaccard[, j] - max(jaccard[, j])) <= 1e-12) > 1L
    data.frame(run_id = run_id, kind = kind, reference_module = ref_levels[i], reference_size = ref_sizes[i],
               candidate_module = if (found) test_levels[j] else 0L, candidate_size = if (found) test_sizes[j] else 0L,
               overlap_genes = overlap, best_jaccard = if (found) jaccard[i, j] else 0,
               reference_recovered_fraction = overlap / ref_sizes[i],
               candidate_overlap_fraction = if (found) overlap / test_sizes[j] else 0,
               reciprocal_best_match = reciprocal, best_match_tie = best_tie, candidate_reverse_best_tie = reverse_tie,
               unique_reciprocal_best_match = reciprocal && !best_tie && !reverse_tie)
  })
  do.call(rbind, rows)
}

center_batches <- function(expression, batch) {
  for (indices in split(seq_len(nrow(expression)), as.character(batch))) {
    expression[indices, ] <- sweep(expression[indices, , drop = FALSE], 2L, colMeans(expression[indices, , drop = FALSE]), "-")
  }
  expression
}

# Mean / median signed bicor among a module's genes within each batch (at most coherence_max_genes_per_module genes).
within_batch_coherence <- function(original, labels, batch, s, settings) {
  groups <- split(seq_len(nrow(original)), as.character(batch))
  rows <- list()
  for (module in sort(unique(as.integer(labels[labels != 0L])))) {
    all_genes <- which(labels == module)
    set.seed(s$validation_seed + s$coherence_seed_offset + module)
    selected <- if (length(all_genes) > s$coherence_max_genes_per_module) {
      sort(all_genes[sample.int(length(all_genes), s$coherence_max_genes_per_module)])
    } else all_genes
    for (batch_name in names(groups)) {
      indices <- groups[[batch_name]]
      record <- data.frame(batch = batch_name, reference_module = module, samples = length(indices),
                           module_genes_total = length(all_genes), module_genes_sampled = length(selected),
                           variable_genes = NA_integer_, mean_signed_bicor = NA_real_, median_signed_bicor = NA_real_,
                           positive_correlation_fraction = NA_real_, status = "insufficient_batch_samples")
      if (length(indices) >= s$within_batch_min_samples) {
        x <- original[indices, selected, drop = FALSE]
        variable <- apply(x, 2L, stats::var) > 0
        record$variable_genes <- sum(variable)
        record$status <- "insufficient_variable_genes"
        if (sum(variable) >= 2L) {
          correlations <- WGCNA::bicor(x[, variable, drop = FALSE], maxPOutliers = settings$max_p_outliers,
                                       pearsonFallback = "individual", quick = 0, nThreads = settings$r_threads)
          values <- correlations[upper.tri(correlations)]
          values <- values[is.finite(values)]
          record$status <- "no_finite_correlations"
          if (length(values)) {
            record[c("mean_signed_bicor", "median_signed_bicor", "positive_correlation_fraction")] <-
              list(mean(values), median(values), mean(values > 0))
            record$status <- "descriptive_within_batch"
          }
        }
      }
      rows[[length(rows) + 1L]] <- record
    }
  }
  do.call(rbind, rows)
}

rule <- load_rule()
p <- rule$params
settings <- network_settings(p)
s <- lapply(p[startsWith(names(p), "stability.")], as.numeric)
names(s) <- sub("^stability\\.", "", names(s))
alternate_rebuilds <- as.integer(p$alternate_block_rebuilds)
original <- read_people_matrix(rule$input$expression)
adjusted <- read_people_matrix(rule$input$adjusted)
people <- read_text_table(rule$input$analysable)
reference_table <- read_text_table(rule$input$reference)
power <- as.integer(read_text_table(rule$input$power)$power)
stopifnot(identical(dimnames(original), dimnames(adjusted)), identical(reference_table$gene, colnames(adjusted)),
          p$reference_column %in% names(reference_table), length(power) == 1L, !is.na(power))
genes <- colnames(adjusted)
ids <- rownames(adjusted)
batch <- people$batch[match(ids, people$participant_id)]
if (anyNA(batch) || any(!nzchar(batch))) stop("batch missing for a person in the network")
reference <- as.integer(reference_table[[p$reference_column]])
if (!any(reference != 0L)) stop("the reference network has no module to validate")
blocks <- setNames(as.integer(reference_table$block), genes)
if (length(unique(blocks)) == 1L) settings$max_block_size <- ncol(adjusted)  # single-block reference
if (nrow(adjusted) < s$validation_min_train_samples + s$validation_min_test_samples) stop("too few people for the validation minimums")
cat("reference:", p$reference_column, "|", length(unique(reference[reference != 0L])), "modules,", sum(reference == 0L),
    "grey genes | blocks", length(unique(blocks)), "| power", power, "| people", length(ids), "| batches", length(unique(batch)), "\n")

folds <- batch_folds(batch, s$batch_folds, s$validation_seed)
row_folds <- folds$fold[match(batch, folds$batch)]
for (fold in seq_len(s$batch_folds)) {
  if (sum(row_folds == fold) < s$validation_min_test_samples || sum(row_folds != fold) < s$validation_min_train_samples) {
    stop("batch fold ", fold, " violates the sample minimums")
  }
}
matches <- list(); runs <- list(); assignments <- list(); membership <- list()
preservation <- list(); preservation_status <- list(); preservation_qc <- list()
record_fit <- function(fit, indices, run_id, kind, seed) {
  candidate <- unname(fit$colors)
  found <- module_matches(reference, candidate, run_id, kind)
  matches[[run_id]] <<- found
  runs[[run_id]] <<- data.frame(run_id = run_id, kind = kind, seed = seed, samples = length(indices),
      batches = length(unique(batch[indices])), modules = length(unique(candidate[candidate != 0L])),
      assigned_gene_fraction = mean(candidate != 0L),
      weighted_mean_best_jaccard = if (!is.null(found)) weighted.mean(found$best_jaccard, found$reference_size) else NA_real_,
      ARI_reference_assigned_genes = ari(reference, candidate),
      median_best_jaccard = if (!is.null(found)) median(found$best_jaccard) else NA_real_,
      reciprocal_match_fraction = if (!is.null(found)) mean(found$reciprocal_best_match) else NA_real_,
      unique_reciprocal_match_fraction = if (!is.null(found)) mean(found$unique_reciprocal_best_match) else NA_real_,
      blocks = length(unique(fit$blocks)), genes = length(genes))
  assignments[[run_id]] <<- data.frame(run_id = run_id, kind = kind, gene = genes, module = candidate)
  membership[[run_id]] <<- data.frame(run_id = run_id, kind = kind, participant_id = ids, batch = batch,
                                      included_in_fit = seq_along(ids) %in% indices)
  cat(run_id, ": people", length(indices), "| modules", runs[[run_id]]$modules, "| ARI",
      signif(runs[[run_id]]$ARI_reference_assigned_genes, 4), "\n")
  candidate
}

for (replicate in seq_len(s$participant_resamples)) {
  seed <- as.integer(s$validation_seed + replicate)
  indices <- subsample(batch, s$participant_fraction, seed)
  if (length(indices) < s$validation_min_train_samples) stop("a participant subsample is too small")
  fit <- fit_wgcna_network(adjusted[indices, , drop = FALSE], blocks, power, settings, seed)
  record_fit(fit, indices, sprintf("participant_%02d", replicate), "participant_subsample", seed)
}

for (fold in seq_len(s$batch_folds)) {
  seed <- as.integer(s$validation_seed + s$batch_fold_seed_offset + fold)
  training <- which(row_folds != fold)
  testing <- which(row_folds == fold)
  run_id <- sprintf("batch_fold_%02d", fold)
  fit <- fit_wgcna_network(adjusted[training, , drop = FALSE], blocks, power, settings, seed)
  train_labels <- record_fit(fit, training, run_id, "batch_group_holdout", seed)
  train_x <- center_batches(original[training, , drop = FALSE], batch[training])
  test_x <- center_batches(original[testing, , drop = FALSE], batch[testing])
  train_qc <- WGCNA::goodSamplesGenes(train_x, verbose = 0)
  test_qc <- WGCNA::goodSamplesGenes(test_x, verbose = 0)
  if (!all(train_qc$goodSamples) || !all(test_qc$goodSamples)) stop("centred preservation input flagged people")
  eligible <- train_qc$goodGenes & test_qc$goodGenes
  preservation_qc[[fold]] <- data.frame(fold = fold, gene = genes, training_variable = train_qc$goodGenes,
                                        heldout_variable = test_qc$goodGenes, eligible_for_preservation = eligible)
  labels <- train_labels[eligible]
  positive_modules <- sort(unique(labels[labels != 0L]))
  status <- data.frame(fold = fold, training_samples = length(training), heldout_samples = length(testing),
                       genes_available = sum(eligible), genes_omitted_for_variance = sum(!eligible),
                       training_modules = length(positive_modules), status = "no_informative_training_modules")
  if (sum(eligible) >= 4L && length(positive_modules)) {
    preserved <- WGCNA::modulePreservation(
      multiData = list(training = list(data = train_x[, eligible, drop = FALSE]), heldout = list(data = test_x[, eligible, drop = FALSE])),
      multiColor = list(training = labels), dataIsExpr = TRUE, networkType = "signed", corFnc = "bicor",
      # passed as a string: a list loses the quotes of character options in WGCNA 1.74
      corOptions = paste0("use = 'p', maxPOutliers = ", settings$max_p_outliers,
                          ", pearsonFallback = 'individual', nThreads = ", settings$r_threads),
      referenceNetworks = 1L, testNetworks = 2L, nPermutations = s$preservation_permutations,
      randomSeed = seed, maxModuleSize = s$preservation_max_module_size,
      maxGoldModuleSize = s$preservation_max_gold_module_size, quickCor = 0,
      calculateQvalue = FALSE, calculateCor.kIMall = FALSE, calculateClusterCoeff = FALSE,
      checkData = FALSE, greyName = 0L, savePermutedStatistics = FALSE, loadPermutedStatistics = FALSE,
      parallelCalculation = FALSE, useInterpolation = FALSE, discardInvalidOutput = FALSE, verbose = 1)
    observed <- preserved$preservation$observed[[1]][[2]]
    z <- preserved$preservation$Z[[1]][[2]]
    stopifnot(identical(rownames(observed), rownames(z)))
    result <- data.frame(fold = fold, training_module = rownames(observed),
                        is_training_module = rownames(observed) %in% as.character(positive_modules))
    for (column in names(observed)) result[[paste0("observed_", column)]] <- observed[[column]]
    for (column in names(z)) result[[paste0("Z_", column)]] <- z[[column]]
    result$training_samples <- length(training)
    result$heldout_samples <- length(testing)
    result$preservation_gene_universe <- sum(eligible)
    result$max_module_size <- s$preservation_max_module_size
    result$permutations <- s$preservation_permutations
    preservation[[fold]] <- result
    status$status <- "completed_internal_preservation"
  }
  preservation_status[[fold]] <- status
  cat("preservation", run_id, ":", status$status, "| genes", sum(eligible), "| training modules", length(positive_modules), "\n")
}

for (replicate in seq_len(alternate_rebuilds)) {
  seed <- as.integer(s$validation_seed + s$alternate_seed_offset + replicate)
  fit <- fit_wgcna_network(adjusted, make_shared_blocks(adjusted, settings, seed = seed), power, settings, seed)
  record_fit(fit, seq_along(ids), sprintf("alternate_blocks_%02d", replicate), "alternate_gene_blocks", seed)
}

match_table <- do.call(rbind, matches)
summary_rows <- list()
for (kind in unique(match_table$kind)) for (module in sort(unique(match_table$reference_module))) {
  t <- match_table[match_table$kind == kind & match_table$reference_module == module, , drop = FALSE]
  if (!nrow(t)) next
  summary_rows[[length(summary_rows) + 1L]] <- data.frame(kind = kind, reference_module = module,
      reference_size = t$reference_size[1], runs = nrow(t), median_best_jaccard = median(t$best_jaccard),
      minimum_best_jaccard = min(t$best_jaccard), p10_best_jaccard = unname(stats::quantile(t$best_jaccard, 0.1)),
      median_recovered_fraction = median(t$reference_recovered_fraction),
      reciprocal_match_fraction = mean(t$reciprocal_best_match),
      unique_reciprocal_match_fraction = mean(t$unique_reciprocal_best_match))
}
module_summary <- do.call(rbind, summary_rows)
print(module_summary[, c("kind", "reference_module", "reference_size", "median_best_jaccard", "minimum_best_jaccard")], row.names = FALSE)
preservation <- if (length(preservation)) do.call(rbind, preservation) else
  data.frame(fold = integer(), training_module = character(), is_training_module = logical())
write_csv(folds, rule$output$batch_folds)
write_csv(do.call(rbind, membership), rule$output$membership)
write_csv(do.call(rbind, runs), rule$output$runs)
write_csv(match_table, rule$output$matches)
write_csv(do.call(rbind, assignments), rule$output$resampled_modules)
write_csv(preservation, rule$output$preservation)
write_csv(do.call(rbind, preservation_status), rule$output$preservation_status)
write_csv(do.call(rbind, preservation_qc), rule$output$preservation_gene_qc)
write_csv(module_summary, rule$output$module_summary)
write_csv(within_batch_coherence(original, reference, batch, s, settings), rule$output$coherence)

grDevices::png(rule$output$fig_stability, width = 1800, height = 1050, res = 160)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 1))
boxplot(split(match_table$best_jaccard, match_table$kind), ylim = c(0, 1), col = "#5A9BA9", ylab = "Best module Jaccard",
        main = "Assignment stability (all reference modules)")
participant <- module_summary[module_summary$kind == "participant_subsample", , drop = FALSE]
plot(seq_len(nrow(participant)), participant$median_best_jaccard, ylim = c(0, 1), pch = 16, xaxt = "n", col = "#356C8C",
     xlab = "Reference module", ylab = "Best module Jaccard", main = "Participant subsampling (median, minimum)")
axis(1, at = seq_len(nrow(participant)), labels = participant$reference_module)
points(seq_len(nrow(participant)), participant$minimum_best_jaccard, pch = 1, col = "#356C8C")
invisible(grDevices::dev.off())
