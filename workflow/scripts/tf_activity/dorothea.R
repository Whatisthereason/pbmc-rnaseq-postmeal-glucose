# Snapshot of the human DoRothEA TF-target resource installed in the image. No download, no alias expansion.
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
rule <- load_rule()
cat("dorothea", as.character(packageVersion("dorothea")), "| arrow", as.character(packageVersion("arrow")), "\n")
env <- new.env(parent=baseenv())
utils::data("dorothea_hs", package="dorothea", envir=env)
if (!exists("dorothea_hs", envir=env, inherits=FALSE)) stop("Installed human DoRothEA resource is unavailable")
resource <- as.data.frame(env$dorothea_hs)
if (!all(c("tf", "target", "mor", "confidence") %in% names(resource))) stop("Unexpected DoRothEA schema")
resource <- resource[,c("tf", "target", "mor", "confidence")]
resource$tf <- as.character(resource$tf); resource$target <- as.character(resource$target)
resource$confidence <- as.character(resource$confidence)
if (anyNA(resource) || any(!nzchar(resource$tf)) || any(!nzchar(resource$target)) ||
    !is.numeric(resource$mor) || any(!is.finite(resource$mor)) || any(abs(resource$mor) != 1) ||
    any(!resource$confidence %in% LETTERS[1:5])) stop("Invalid installed TF-target resource")
resource <- resource[order(resource$tf, resource$target, resource$confidence, resource$mor),]
rownames(resource) <- NULL
arrow::write_csv_arrow(resource, rule$output$snapshot)
cat("resource rows:", nrow(resource), "| TFs:", length(unique(resource$tf)), "| per confidence:",
    paste(names(table(resource$confidence)), table(resource$confidence), sep="=", collapse=" "), "\n")
