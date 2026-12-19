# Shared by the tf_activity R rules: CSV reading with Arrow's parser (exact doubles) and named columns forced to a type.
read_csv_typed <- function(path, strings, doubles = character()) {
  stopifnot(file.exists(path), file.size(path) > 0)
  types <- c(setNames(rep(list(arrow::utf8()), length(strings)), strings),
             setNames(rep(list(arrow::float64()), length(doubles)), doubles))
  x <- as.data.frame(arrow::read_csv_arrow(path, col_types = do.call(arrow::schema, types)))
  stopifnot(nrow(x) > 0, all(c(strings, doubles) %in% names(x)))
  x
}

# People and genes of module coexpression's matrices, in its order (sample_qc: participant_id; gene_qc: gene).
# Every person and gene used must pass WGCNA's check in both variants (common_good); otherwise stop for review.
read_rna_index <- function(gene_qc, sample_qc) {
  g <- read_csv_typed(gene_qc, c("gene", "common_good"))
  s <- read_csv_typed(sample_qc, c("participant_id", "common_good"))   # flags as text: true/True both accepted
  stopifnot(!anyNA(g$gene), !anyDuplicated(g$gene), !anyNA(s$participant_id), !anyDuplicated(s$participant_id))
  if (any(toupper(g$common_good) != "TRUE") || any(toupper(s$common_good) != "TRUE"))
    stop("coexpression flags a gene or person as not good (common_good); nobody and no gene is dropped automatically")
  list(genes = g$gene, people = s$participant_id)
}

# Expression file of module coexpression: people x genes (participant_id, then one column per gene symbol), returned
# as genes x people (VIPER's orientation). People and genes must match the QC tables exactly, in order.
read_expression <- function(path, genes, people) {
  x <- read_csv_typed(path, "participant_id", genes)
  if (!identical(names(x), c("participant_id", genes)) || !identical(x$participant_id, people))
    stop("Expression people/genes differ from coexpression's QC tables (order included): ", path)
  m <- t(as.matrix(x[-1])); dimnames(m) <- list(genes, people)
  if (any(!is.finite(m))) stop("Nonfinite expression value: ", path)
  m
}

# The scored regulon (regulon rule's audit and coverage): each eligible TF with its used targets, signs (mor) and unit
# likelihood for each distinct signed target, as viper::viper expects.
read_regulon <- function(audit, coverage) {
  coverage <- read_csv_typed(coverage, "tf")
  eligible <- as.character(coverage$tf[coverage$eligible])
  used <- read_csv_typed(audit, c("tf", "target", "confidence"), "mor")
  used <- used[used$used_for_scoring,,drop=FALSE]
  stopifnot(length(eligible) > 0, setequal(unique(used$tf), eligible))
  setNames(lapply(eligible, function(tf) {
    d <- used[used$tf==tf,,drop=FALSE]
    list(tfmode=setNames(d$mor, d$target), likelihood=setNames(rep(1, nrow(d)), d$target))
  }), eligible)
}
