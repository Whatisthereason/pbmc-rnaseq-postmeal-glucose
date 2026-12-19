# Rule cgm_lme4 (R side of the mixed model): per dinner outcome, a linear mixed model with a random intercept per
# person, fitted by REML (lme4): with the five z-scored dinner covariates (adjusted) and without them (unadjusted).
# Writes between-person and residual variance, both ICCs and the covariate slopes, and each person's random
# intercept (BLUP) from the adjusted model.
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
suppressMessages(library(lme4))
rule <- load_rule()
p <- rule$params

d <- read.csv(rule$input$model_input, check.names = FALSE, colClasses = c(participant_id = "character"))
outs <- c(grep(paste0("^", p$outcome_prefix), names(d), value = TRUE), strsplit(p$scalar_outcomes, ",")[[1]])
zs <- grep(paste0("^", p$covariate_prefix), names(d), value = TRUE)
if (!all(outs %in% names(d)) || length(zs) == 0 || anyNA(d[c(outs, zs)])) stop("model input: missing outcome/covariate columns or NA values")
d$participant_id <- factor(d$participant_id)  # ids as text; for ids of equal length the level order equals the numeric order

vc <- function(m) { v <- as.data.frame(VarCorr(m)); c(v$vcov[1], v$vcov[2]) }  # person variance, residual variance
res <- list(); bl <- data.frame(participant_id = levels(d$participant_id), stringsAsFactors = FALSE)
for (y in outs) {
  m1 <- lmer(as.formula(paste(y, "~", paste(zs, collapse = " + "), "+ (1|participant_id)")), d, REML = TRUE)
  m0 <- lmer(as.formula(paste(y, "~ 1 + (1|participant_id)")), d, REML = TRUE)
  a <- vc(m1); b <- vc(m0)
  res[[y]] <- data.frame(outcome = y, s2b = a[1], s2e = a[2], icc_adj = a[1] / sum(a), icc_unadj = b[1] / sum(b),
                         n_dinners = nrow(d), n_persons = nlevels(d$participant_id), t(fixef(m1)[-1]))
  u <- ranef(m1)$participant_id; bl[[paste0("blup_", y)]] <- u[bl$participant_id, 1]
}
write.csv(do.call(rbind, res), rule$output$variance_table, row.names = FALSE)
write.csv(bl, rule$output$blups, row.names = FALSE)
cat("lme4", as.character(packageVersion("lme4")), "| dinners", nrow(d), "| persons", nlevels(d$participant_id), "| outcomes", length(outs), "\n")
