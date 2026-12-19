# R part of the v2 smoke test. Runs OFFLINE on simulated data only.
# 1. Every R package loads.  2. IOBR reads all 12 data files from the baked
# cache (no download).  3. All nine IOBR methods run.  4. CIBERSORT recovers
# pure LM22 profiles.  5. fastTopics, WGCNA and limma do a tiny fit.
# 6. fastFMM, viper, DoRothEA and GO.db: one tiny call each.
# Exit status 1 if any REQUIRED check fails.

fail <- character(0)
req <- function(ok, what) {
  cat(sprintf("%-6s %s\n", if (ok) "OK" else "FAIL", what))
  if (!ok) fail <<- c(fail, what)
}

cat("== R packages\n")
pk <- c("WGCNA", "limma", "edgeR", "DESeq2", "preprocessCore", "decoupleR", "progeny",
        "immunedeconv", "lme4", "arrow", "data.table", "e1071", "nnls",
        "IOBR", "fastTopics", "GSVA", "sva", "fgsea", "EnhancedVolcano", "org.Hs.eg.db",
        "ggpubr", "ggrepel", "RColorBrewer", "pROC", "patchwork", "survival", "survminer",
        "glmnet", "limSolve", "pracma", "MASS", "BiocParallel", "foreach", "doParallel",
        "tidyverse", "IRkernel", "variancePartition",
        "jsonlite", "AnnotationDbi", "GO.db", "viper", "dorothea", "fastFMM", "cAIC4", "lmeresampler")
for (p in pk) {
  ok <- suppressPackageStartupMessages(requireNamespace(p, quietly = TRUE))
  req(ok, sprintf("%-16s %s", p, if (ok) as.character(packageVersion(p)) else "not loadable"))
}
suppressPackageStartupMessages({ library(IOBR); library(dplyr) })

cat("== IOBR data cache (offline)\n")
cache <- getOption("IOBR.cache_dir")
req(!is.null(cache) && dir.exists(cache), paste("IOBR.cache_dir =", cache))
need <- c("lm22", "BRef", "TRef", "mRNA_cell_default", "xCell.data", "quantiseq_data",
          "cancer_type_genes", "immuneCuratedData", "ips_gene_set", "PurityDataAffy",
          "SI_geneset", "common_genes")
for (n in need) {
  x <- tryCatch(IOBR::load_data(n), error = function(e) NULL)
  req(!is.null(x), paste("load_data:", n))
}

cat("== simulated PBMC-like mixture (30 samples, blood reference BRef)\n")
set.seed(1)
bref <- IOBR::load_data("BRef")$refProfiles          # genes x 6 blood cell types, linear
lm22 <- as.matrix(IOBR::load_data("lm22"))
genes <- union(rownames(bref), rownames(lm22))
P <- matrix(rgamma(6 * 30, shape = 2), 6, 30); P <- sweep(P, 2, colSums(P), "/")
B <- matrix(0, length(genes), 6, dimnames = list(genes, colnames(bref)))
B[rownames(bref), ] <- as.matrix(bref)
mix <- B %*% P * matrix(exp(rnorm(length(genes) * 30, 0, 0.2)), length(genes), 30)
mix[mix < 0] <- 0
colnames(mix) <- sprintf("S%02d", 1:30)
mix <- as.data.frame(mix[rowSums(mix) > 0, ])
cat("mixture:", nrow(mix), "genes x", ncol(mix), "samples; max", round(max(mix)), "(linear)\n")

cat("== all nine IOBR methods\n")
run <- function(label, expr) {
  t0 <- Sys.time()
  res <- tryCatch(expr, error = function(e) e)
  ok <- !inherits(res, "error") && is.data.frame(res) && nrow(res) == ncol(mix)
  msg <- if (inherits(res, "error")) conditionMessage(res) else sprintf("%d columns, %.1f s", ncol(res), as.numeric(difftime(Sys.time(), t0, units = "secs")))
  req(ok, sprintf("%-14s %s", label, substr(msg, 1, 150)))
  invisible(res)
}
cib <- run("cibersort",     deconvo_tme(eset = mix, method = "cibersort",     arrays = FALSE, perm = 10))
run("cibersort_abs", deconvo_tme(eset = mix, method = "cibersort_abs", arrays = FALSE, perm = 10))
run("quantiseq",     deconvo_tme(eset = mix, method = "quantiseq", tumor = FALSE, arrays = FALSE, scale_mrna = TRUE))
run("epic",          deconvo_tme(eset = mix, method = "epic", tumor = FALSE, arrays = FALSE))
run("mcpcounter",    deconvo_tme(eset = mix, method = "mcpcounter"))
run("xcell",         deconvo_tme(eset = mix, method = "xcell", arrays = FALSE))
run("estimate",      deconvo_tme(eset = mix, method = "estimate"))
run("timer",         deconvo_tme(eset = mix, method = "timer", group_list = rep("sarc", ncol(mix))))
run("ips",           deconvo_tme(eset = mix, method = "ips", plot = FALSE))

cat("== CIBERSORT functional check: pure LM22 profiles as samples\n")
pure <- as.data.frame(lm22); colnames(pure) <- paste0("pure_", seq_len(ncol(lm22)))
cp <- tryCatch(deconvo_tme(eset = pure, method = "cibersort", arrays = FALSE, perm = 10),
               error = function(e) e)
if (inherits(cp, "error")) {
  req(FALSE, paste("CIBERSORT on pure profiles:", conditionMessage(cp)))
} else {
  frac <- as.matrix(cp[, grepl("_CIBERSORT$", colnames(cp))])
  frac <- frac[, seq_len(ncol(lm22)), drop = FALSE]
  hit <- sum(apply(frac, 1, which.max) == seq_len(ncol(lm22)))
  req(hit >= 20, sprintf("CIBERSORT: own cell type is the largest fraction for %d of 22 pure profiles (need >= 20)", hit))
}

cat("== fastTopics, WGCNA, limma tiny fits\n")
X <- matrix(rpois(60 * 200, 3), 60, 200)
ft <- tryCatch(fastTopics::fit_topic_model(X, k = 3, numiter.main = 5, numiter.refine = 5, verbose = "none"),
               error = function(e) e)
req(!inherits(ft, "error"), paste("fastTopics fit_topic_model k=3:", if (inherits(ft, "error")) conditionMessage(ft) else "ok"))
x <- matrix(rnorm(40 * 200), 40, 200)
sft <- WGCNA::pickSoftThreshold(x, powerVector = c(4, 6), verbose = 0)
req(nrow(sft$fitIndices) == 2, "WGCNA pickSoftThreshold")
fit <- limma::eBayes(limma::lmFit(t(x), model.matrix(~ rnorm(40))))
req(nrow(fit$coefficients) == 200, "limma lmFit/eBayes")

cat("== fastFMM, viper, DoRothEA, GO.db tiny calls\n")
# fui as the pipeline calls it: 30 people x 4 curves of 13 points, one covariate.
d <- data.frame(participant_id = factor(rep(1:30, each = 4)), x = rnorm(120))
d$Y <- outer(d$x, sin(seq(0, pi, length.out = 13))) + rnorm(30)[d$participant_id] + matrix(rnorm(120 * 13, 0, 0.3), 120, 13)
fm <- tryCatch(fastFMM::fui(Y ~ x + (1 | participant_id), data = d, family = "gaussian", var = FALSE, analytic = TRUE,
                            parallel = FALSE, silent = TRUE, nknots_min = 5, subj_id = "participant_id", n_cores = 1),
               error = function(e) e)
req(!inherits(fm, "error") && identical(dim(fm$betaHat), c(2L, 13L)) && all(is.finite(fm$betaHat)),
    paste("fastFMM fui:", if (inherits(fm, "error")) conditionMessage(fm) else "betaHat 2 x 13"))
e <- matrix(rnorm(6 * 10), 6, 10, dimnames = list(paste0("G", 1:6), paste0("S", 1:10)))
reg <- list(TF1 = list(tfmode = c(G1 = 1, G2 = 1, G3 = -1), likelihood = c(G1 = 1, G2 = 1, G3 = 1)),
            TF2 = list(tfmode = c(G4 = 1, G5 = -1, G6 = 1), likelihood = c(G4 = 1, G5 = 1, G6 = 1)))
vp <- tryCatch(viper::viper(e, reg, minsize = 3, verbose = FALSE), error = function(e) e)
req(!inherits(vp, "error") && identical(dim(vp), c(2L, 10L)) && all(is.finite(vp)),
    paste("viper with 3-gene regulons:", if (inherits(vp, "error")) conditionMessage(vp) else "2 x 10"))
env <- new.env()
tryCatch(utils::data("dorothea_hs", package = "dorothea", envir = env), error = function(e) NULL)
req(exists("dorothea_hs", envir = env, inherits = FALSE) && nrow(env$dorothea_hs) > 0 &&
    all(c("tf", "confidence", "target", "mor") %in% names(env$dorothea_hs)), "dorothea_hs data")
term <- tryCatch(AnnotationDbi::Term(GO.db::GOTERM[["GO:0006955"]]), error = function(e) conditionMessage(e))
req(identical(term, "immune response"), paste("GO.db GO:0006955 ->", term))

if (length(fail)) {
  cat("\nR SMOKE TEST FAILED:", length(fail), "check(s)\n"); quit(status = 1)
}
cat("R SMOKE TEST PASSED\n")
