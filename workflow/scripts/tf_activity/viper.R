# VIPER activity of each scored TF in each sample, for both expression variants.
# Each gene is z-scored with its whole-cohort mean/SD (regulon rule); every background gene is ranked, not only targets.
# The scores are relative inferred activities (NES), not protein amounts or per-sample p-values.
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "tf_activity.R"))
rule <- load_rule()
min_targets <- as.numeric(rule$params$min_targets); chunk <- as.integer(rule$params$sample_chunk_size)
cat("viper", as.character(packageVersion("viper")), "| arrow", as.character(packageVersion("arrow")), "\n")
rna <- read_rna_index(rule$input$gene_qc, rule$input$sample_qc)
samples <- rna$people; ns <- length(samples)
scaling <- read_csv_typed(rule$input$scaling, "gene")
genes <- scaling$gene; usable <- scaling$common_background
stopifnot(identical(genes, rna$genes), is.logical(usable), !anyNA(usable))
regulon <- read_regulon(rule$input$audit, rule$input$coverage)
eligible <- names(regulon)
warnings <- list(); widx <- 0L
for (variant in c("original", "batch_adjusted")) {
  x <- read_expression(rule$input[[variant]], genes, samples)
  x <- x[usable,,drop=FALSE]
  mu <- scaling[[paste0(variant, "_mean")]][usable]; sdv <- scaling[[paste0(variant, "_sd")]][usable]
  result <- matrix(NA_real_, length(eligible), ns, dimnames=list(eligible, samples))
  # Chunks reuse the whole-cohort means/SDs; they never refit scaling.
  for (start in seq.int(1L, ns, by=chunk)) {
    jj <- seq.int(start, min(ns, start+chunk-1L))
    signature <- (x[,jj,drop=FALSE] - mu) / sdv
    activity <- withCallingHandlers(viper::viper(signature, regulon, method="none", minsize=min_targets,
      nes=TRUE, pleiotropy=FALSE, bootstraps=0, adaptive.size=FALSE,
      eset.filter=FALSE, cores=1, verbose=FALSE), warning=function(w) {
        widx <<- widx+1L
        warnings[[widx]] <<- data.frame(variant=variant, sample_chunk=start, message=conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    if (!is.matrix(activity) || !setequal(rownames(activity), eligible) ||
        !identical(colnames(activity), samples[jj]) || any(!is.finite(activity))) stop("VIPER output identifiers or values are invalid")
    result[,jj] <- activity[eligible,,drop=FALSE]
  }
  if (any(!is.finite(result))) stop("Incomplete VIPER matrix")
  arrow::write_csv_arrow(data.frame(participant_id=samples, t(result), check.names=FALSE), rule$output[[variant]])
  cat("VIPER", variant, "| samples:", ns, "| regulators:", length(eligible), "| background genes:", sum(usable), "\n")
  rm(x, signature, activity); gc()
}
arrow::write_csv_arrow(if(length(warnings)) do.call(rbind,warnings) else
  data.frame(variant=character(), sample_chunk=integer(), message=character()), rule$output$warnings)
cat("VIPER warnings:", length(warnings), "\n")
