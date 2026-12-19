# IOBR deconvolution of all kept people with ONE method.
# Each method is its own rule (iobr_<method>), so the runner continues after an interruption with the methods
# still missing. The method is named by the key of the rule's single output.
# A trial on 50 people showed that every method runs on our input and that IOBR's CIBERSORT agrees
# with our own nu-SVR (Spearman 0.99-1.00).
# Each method is called once on all people (xCell, TIMER and IPS depend on which people are run together).
# IOBR settings used for all methods (blood, linear input):
#   input is linear CPM (not log(TPM+1): IOBR's CIBERSORT applies 2^x to small values);
#   quantiseq and epic with tumor = FALSE (blood);  timer needs a cancer type: TIMER_CANCER.
# timer, estimate and ips are tumour methods: not used as cell fractions.
# Inputs:  raw counts, analysable samples, kept people (as rule abis)
# Output:  one row per kept person (participant_id + the method's columns)
# Lines that start with "iobr|" are the summary; no IDs are printed (people are P0001... inside IOBR).
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
suppressPackageStartupMessages({library(arrow); library(IOBR)})
rule <- load_rule()
TIMER_CANCER <- rule$params$timer_cancer   # TIMER needs a cancer type; there is no right value for healthy blood
say <- function(...) cat("iobr|", format(Sys.time(), "%H:%M"), sprintf(...), "\n")
name <- names(rule$output)
stopifnot(length(name) == 1)
say("%s | IOBR %s | seed %s", name, format(packageVersion("IOBR")), rule$params$seed)

# ---- input: exactly as in rule abis ----
raw    <- as.data.frame(read_csv_arrow(rule$input$raw_counts))   # genes x people
people <- read.csv(rule$input$analysable, colClasses = c(participant_id = "character"))
keep   <- read.csv(rule$input$keep, colClasses = c(participant_id = "character", keep = "logical"))
stopifnot(is.character(raw$gene), is.numeric(people$library_size))
kept <- as.character(keep$participant_id[keep$keep])
genes <- as.character(raw$gene)
m <- as.matrix(raw[, intersect(kept, colnames(raw))])
rm(raw)
nz <- rowSums(m) > 0
m <- rowsum(m[nz, , drop = FALSE], genes[nz])    # genes with any count; duplicate names summed
ids <- colnames(m)
lib <- setNames(as.numeric(people$library_size), as.character(people$participant_id))[ids]
cpm <- as.data.frame(sweep(m, 2, lib / 1e6, "/"))
rm(m); invisible(gc())
code <- sprintf("P%04d", seq_along(ids))
colnames(cpm) <- code
say("input: %d genes x %d people; largest value %.0f (linear CPM)", nrow(cpm), ncol(cpm), max(cpm))

# ---- the methods, fast ones first (the rules keep this order) ----
methods <- list(
  mcpcounter    = function() deconvo_tme(eset = cpm, method = "mcpcounter"),
  ips           = function() deconvo_tme(eset = cpm, method = "ips", plot = FALSE),
  epic          = function() deconvo_tme(eset = cpm, method = "epic", tumor = FALSE, arrays = FALSE),
  estimate      = function() deconvo_tme(eset = cpm, method = "estimate"),
  xcell         = function() deconvo_tme(eset = cpm, method = "xcell", arrays = FALSE),
  timer         = function() deconvo_tme(eset = cpm, method = "timer", group_list = rep(TIMER_CANCER, ncol(cpm))),
  quantiseq     = function() deconvo_tme(eset = cpm, method = "quantiseq", tumor = FALSE, arrays = FALSE, scale_mrna = TRUE),
  cibersort     = function() deconvo_tme(eset = cpm, method = "cibersort", arrays = FALSE, perm = 200),
  cibersort_abs = function() deconvo_tme(eset = cpm, method = "cibersort_abs", arrays = FALSE, perm = 200))
stopifnot(name %in% names(methods))

set.seed(as.integer(rule$params$seed))     # CIBERSORT's permutations use random numbers
t0 <- Sys.time()
out <- tryCatch(methods[[name]](), error = function(e) e)
mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
if (inherits(out, "error")) { say("%-14s FAILED after %.0f min: %s", name, mins, substr(conditionMessage(out), 1, 200)); quit(status = 1) }
out <- as.data.frame(out)
if (nrow(out) != length(ids) || !setequal(out$ID, code)) { say("%-14s FAILED: result does not have one row per person", name); quit(status = 1) }
out <- out[match(code, out$ID), ]
out$ID <- ids
colnames(out)[colnames(out) == "ID"] <- "participant_id"
write_csv_arrow(out, rule$output[[name]])    # CSV with every digit (write.csv keeps 15)
say("%-14s saved: %d people x %d columns, %.0f min", name, nrow(out), ncol(out) - 1, mins)
