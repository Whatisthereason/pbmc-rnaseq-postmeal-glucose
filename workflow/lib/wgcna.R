# WGCNA settings, gene blocks, power choice and network fit shared by the coexpression rules, and their CSV I/O.
# Adapted from the co-author's earlier network functions.

# People x genes matrix from a CSV(.gz) with participant_id first; ids stay text, values double.
read_people_matrix <- function(path) {
  header <- gsub('"', "", strsplit(readLines(path, n = 1L), ",", fixed = TRUE)[[1]])
  types <- c(list(arrow::utf8()), rep(list(arrow::float64()), length(header) - 1L))
  x <- as.data.frame(arrow::read_csv_arrow(path, col_types = do.call(arrow::schema, setNames(types, header)),
                                           skip = 1L, col_names = header))
  stopifnot(identical(header[1], "participant_id"), !anyDuplicated(x[[1]]), !anyDuplicated(header))
  m <- as.matrix(x[-1])
  rownames(m) <- x[[1]]
  m
}

read_text_table <- function(path) utils::read.csv(path, colClasses = "character", check.names = FALSE)

write_csv <- function(frame, path) {
  if (endsWith(path, ".gz")) {
    stream <- arrow::CompressedOutputStream$create(path, codec = "gzip")
    on.exit(stream$close())
    arrow::write_csv_arrow(frame, stream)
  } else arrow::write_csv_arrow(frame, path)
}

people_frame <- function(m) data.frame(participant_id = rownames(m), m, check.names = FALSE)

# The network.* params of a rule as numbers (without defaults: config holds all).
network_settings <- function(params) {
  p <- params[startsWith(names(params), "network.")]
  names(p) <- sub("^network\\.", "", names(p))
  if (!identical(p$network_type, "signed")) stop("The code is written for signed networks only")
  s <- lapply(p[names(p) != "network_type"], function(v) as.numeric(strsplit(v, ",", fixed = TRUE)[[1]]))
  for (name in c("min_module_size", "deep_split", "max_block_size", "r_threads", "network_seed",
                 "soft_threshold_block_size", "fallback_power", "soft_threshold_powers")) s[[name]] <- as.integer(s[[name]])
  s$soft_threshold_powers <- sort(s$soft_threshold_powers)
  s
}

set_network_threads <- function(settings) {
  # Some WGCNA 1.74 internals resolve "bicor" by name, so the package must be attached.
  if (!"package:WGCNA" %in% search()) suppressPackageStartupMessages(library("WGCNA", character.only = TRUE))
  if (settings$r_threads == 1L) WGCNA::disableWGCNAThreads() else WGCNA::enableWGCNAThreads(nThreads = settings$r_threads)
  invisible(NULL)
}

validate_network_expression <- function(datExpr, minimum_samples = 15L) {
  if (!is.matrix(datExpr) || !is.numeric(datExpr) || nrow(datExpr) < minimum_samples || ncol(datExpr) < 4L ||
      any(!is.finite(datExpr))) stop("Network expression must be a finite people x genes matrix (>= 15 people, >= 4 genes)")
  qc <- WGCNA::goodSamplesGenes(datExpr, verbose = 0)
  if (!all(qc$goodSamples) || !all(qc$goodGenes)) stop("Network input QC flags need review; nobody is dropped automatically")
  invisible(TRUE)
}

# Gene blocks of at most max_block_size genes: projectiveKMeans preclusters; an oversized precluster is ordered
# along its leading profile and cut into balanced consecutive pieces.
make_shared_blocks <- function(datExpr, settings, seed = settings$network_seed) {
  ng <- ncol(datExpr)
  maximum <- settings$max_block_size
  if (ng <= maximum) return(setNames(rep(1L, ng), colnames(datExpr)))
  set_network_threads(settings)
  centers <- as.integer(max(2L, min(floor(ng / 20), ceiling(100 * ng / maximum))))
  initial <- as.integer(WGCNA::projectiveKMeans(datExpr, preferredSize = maximum, nCenters = centers,
                         sizePenaltyPower = 5, networkType = "signed", randomSeed = as.integer(seed),
                         checkData = TRUE, imputeMissing = FALSE, verbose = 1)$clusters)
  final <- integer(ng)
  next_block <- 0L
  oversize <- 0L
  for (cluster in sort(unique(initial))) {
    indices <- which(initial == cluster)
    if (length(indices) > maximum) {
      oversize <- oversize + 1L
      x <- sweep(datExpr[, indices, drop = FALSE], 2L, colMeans(datExpr[, indices, drop = FALSE]), "-")
      x <- sweep(x, 2L, sqrt(colSums(x^2)), "/")
      v <- seq_len(ncol(x)) - (ncol(x) + 1) / 2
      v <- v / sqrt(sum(v^2))
      for (iteration in seq_len(8L)) {
        v <- as.vector(crossprod(x, as.vector(x %*% v)))
        norm <- sqrt(sum(v^2))
        if (!is.finite(norm) || norm <= 0) break
        v <- v / norm
      }
      indices <- indices[if (all(is.finite(v))) order(v, colnames(datExpr)[indices]) else order(colnames(datExpr)[indices])]
      pieces <- ceiling(length(indices) / maximum)
      assignments <- ceiling(seq_along(indices) / ceiling(length(indices) / pieces))
      for (piece in unique(assignments)) {
        next_block <- next_block + 1L
        final[indices[assignments == piece]] <- next_block
      }
    } else {
      next_block <- next_block + 1L
      final[indices] <- next_block
    }
  }
  cat("gene blocks:", next_block, "| preclusters:", centers, "| oversized preclusters split:", oversize,
      "| largest block:", max(table(final)), "\n")
  setNames(final, colnames(datExpr))
}

# Scale-free fit table of the signed network over the configured powers; passes = negative slope,
# signed R2 >= soft_threshold_r2 and mean connectivity >= soft_threshold_min_connectivity.
scan_network_power <- function(datExpr, settings, variant) {
  set_network_threads(settings)
  fit <- WGCNA::pickSoftThreshold(datExpr, dataIsExpr = TRUE, powerVector = settings$soft_threshold_powers,
             RsquaredCut = settings$soft_threshold_r2, blockSize = min(settings$soft_threshold_block_size, ncol(datExpr)),
             corFnc = WGCNA::bicor, corOptions = list(use = "pairwise.complete.obs", maxPOutliers = settings$max_p_outliers,
                                                      pearsonFallback = "individual", quick = 0),
             networkType = "signed", moreNetworkConcepts = FALSE, verbose = 1)
  table <- as.data.frame(fit$fitIndices)
  table$variant <- variant
  table$signed_scale_free_R_squared <- -sign(table$slope) * table$SFT.R.sq
  table$passes_prespecified_rule <- with(table, is.finite(signed_scale_free_R_squared) & is.finite(slope) & slope < 0 &
                  signed_scale_free_R_squared >= settings$soft_threshold_r2 &
                  is.finite(mean.k.) & mean.k. >= settings$soft_threshold_min_connectivity)
  table
}

# Smallest power that passes; else the signed-network fallback of the WGCNA FAQ (exploratory network).
choose_network_power <- function(fit_table, settings) {
  if (any(fit_table$passes_prespecified_rule)) {
    list(power = as.integer(min(fit_table$Power[fit_table$passes_prespecified_rule])),
         reason = "smallest_power_with_negative_slope_and_prespecified_fit_and_connectivity")
  } else {
    warning("No scanned power met both fit/connectivity criteria; using the prespecified signed fallback", call. = FALSE)
    list(power = settings$fallback_power, reason = "prespecified_signed_network_fallback_rule_not_met")
  }
}

# One WGCNA network on fixed blocks and power: module labels (0 = grey), eigengenes of non-grey modules
# and each assigned gene's bicor with its own eigengene (kME).
fit_wgcna_network <- function(datExpr, blocks, power, settings, seed = settings$network_seed) {
  validate_network_expression(datExpr)
  if (length(blocks) != ncol(datExpr) || max(table(blocks)) > settings$max_block_size) stop("Gene blocks do not fit the matrix")
  set_network_threads(settings)
  fitted <- WGCNA::blockwiseModules(datExpr, checkMissingData = TRUE,
       blocks = unname(as.integer(blocks)), maxBlockSize = settings$max_block_size,
       blockSizePenaltyPower = Inf, randomSeed = as.integer(seed), loadTOM = FALSE,
       corType = "bicor", maxPOutliers = settings$max_p_outliers, quickCor = 0,
       pearsonFallback = "individual", cosineCorrelation = FALSE,
       power = power, networkType = "signed", replaceMissingAdjacencies = FALSE,
       TOMType = "signed", TOMDenom = "min", saveTOMs = FALSE,
       deepSplit = settings$deep_split, minModuleSize = settings$min_module_size,
       mergeCutHeight = settings$merge_cut_height, impute = FALSE, trapErrors = FALSE,
       numericLabels = TRUE, nThreads = settings$r_threads, useCorOptionsThroughout = TRUE,
       reassignThreshold = 1e-6, minCoreKME = 0.5, minKMEtoStay = 0.3, verbose = 2)
  colors <- setNames(as.integer(fitted$colors), colnames(datExpr))
  assigned <- sort(unique(colors[colors > 0L]))
  # With no module WGCNA may return MEgrey; no grey eigengene is reported as a module.
  MEs <- if (length(assigned)) as.data.frame(fitted$MEs, check.names = FALSE) else data.frame(row.names = rownames(datExpr))
  MEs <- MEs[, !names(MEs) %in% c("ME0", "MEgrey"), drop = FALSE]
  if (!setequal(names(MEs), if (length(assigned)) paste0("ME", assigned) else character())) stop("Module labels and eigengenes disagree")
  if (length(assigned)) MEs <- MEs[, paste0("ME", assigned), drop = FALSE]
  kME <- setNames(rep(NA_real_, ncol(datExpr)), colnames(datExpr))
  for (module in assigned) {
    index <- which(colors == module)
    kME[index] <- as.numeric(WGCNA::bicor(datExpr[, index, drop = FALSE], as.matrix(MEs[paste0("ME", module)]),
                     use = "pairwise.complete.obs", maxPOutliers = settings$max_p_outliers,
                     pearsonFallback = "individual", quick = 0))
  }
  list(colors = colors, MEs = MEs, kME = kME, blocks = blocks, dendrograms = fitted$dendrograms, blockGenes = fitted$blockGenes,
       unmergedColors = setNames(as.integer(fitted$unmergedColors), colnames(datExpr)))
}
