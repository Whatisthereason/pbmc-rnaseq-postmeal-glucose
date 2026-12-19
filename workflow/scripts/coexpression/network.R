# Blockwise WGCNA networks of the batch-adjusted matrix and, as a sensitivity comparison, of the unadjusted one,
# with one common power and the same gene blocks, as in the co-author's earlier analysis.
# Power: scanned on the adjusted matrix, smallest power with a negative slope, signed scale-free R2 and mean
# connectivity above the configured cuts, else the fallback; the unadjusted scan is only reported.
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "wgcna.R"))
options(stringsAsFactors = FALSE, warn = 1)
rule <- load_rule()
settings <- network_settings(rule$params)

gene_qc <- read_text_table(rule$input$gene_qc)
sample_qc <- read_text_table(rule$input$sample_qc)
if (!all(gene_qc$common_good == "true") || !all(sample_qc$common_good == "true")) {
  stop("gene/sample QC flags need review before network construction")
}
adjusted <- read_people_matrix(rule$input$adjusted)
original <- read_people_matrix(rule$input$expression)
stopifnot(identical(dimnames(adjusted), dimnames(original)), identical(colnames(adjusted), gene_qc$gene),
          identical(rownames(adjusted), sample_qc$participant_id), nrow(adjusted) >= 15L)
cat("people x genes:", nrow(adjusted), "x", ncol(adjusted), "| seed", settings$network_seed, "\n")

adjusted_scan <- scan_network_power(adjusted, settings, "batch_adjusted")
choice <- choose_network_power(adjusted_scan, settings)
cat("common power:", choice$power, "|", choice$reason, "\n")
blocks <- make_shared_blocks(adjusted, settings)
adjusted_network <- fit_wgcna_network(adjusted, blocks, choice$power, settings)
original_scan <- scan_network_power(original, settings, "original")
original_network <- fit_wgcna_network(original, blocks, choice$power, settings)
fit_table <- rbind(original_scan, adjusted_scan)

modules <- data.frame(gene = colnames(adjusted), block = unname(blocks),
                      original_module = unname(original_network$colors), batch_adjusted_module = unname(adjusted_network$colors),
                      original_assigned_kME = unname(original_network$kME), batch_adjusted_assigned_kME = unname(adjusted_network$kME))
sizes <- do.call(rbind, lapply(c("original", "batch_adjusted"), function(variant) {
  counts <- table(modules[[paste0(variant, "_module")]])
  data.frame(variant = variant, module = as.integer(names(counts)), genes = as.integer(counts), is_unassigned = names(counts) == "0")
}))
print(sizes, row.names = FALSE)
selected <- adjusted_scan[adjusted_scan$Power == choice$power, , drop = FALSE]
write_csv(fit_table, rule$output$soft_threshold_fit)
write_csv(data.frame(power = choice$power, reason = choice$reason,
                     selected_power_met_rule = if (nrow(selected)) selected$passes_prespecified_rule else NA),
          rule$output$power)
write_csv(modules, rule$output$gene_modules)
write_csv(data.frame(participant_id = rownames(original), original_network$MEs, check.names = FALSE), rule$output$eigengenes_original)
write_csv(data.frame(participant_id = rownames(adjusted), adjusted_network$MEs, check.names = FALSE), rule$output$eigengenes_adjusted)
write_csv(sizes, rule$output$module_sizes)

grDevices::png(rule$output$fig_soft_threshold, width = 1800, height = 900, res = 150)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 1), oma = c(2, 0, 0, 0))
colors <- c(original = "#777777", batch_adjusted = "#0072B2")
plot(NA, xlim = range(settings$soft_threshold_powers), xlab = "Signed-network power", ylab = "Signed scale-free fit R-squared",
     ylim = range(c(fit_table$signed_scale_free_R_squared, settings$soft_threshold_r2, 0), finite = TRUE), main = "Fit")
for (v in names(colors)) {
  rows <- fit_table[fit_table$variant == v, ]
  lines(rows$Power, rows$signed_scale_free_R_squared, type = "b", pch = 16, col = colors[[v]])
}
abline(h = settings$soft_threshold_r2, lty = 2, col = "#888888"); abline(v = choice$power, lty = 3, col = "#D55E00")
legend("bottomright", names(colors), col = colors, pch = 16, bty = "n")
positive <- fit_table$mean.k.[is.finite(fit_table$mean.k.) & fit_table$mean.k. > 0]
plot(NA, xlim = range(settings$soft_threshold_powers), log = "y", xlab = "Signed-network power",
     ylab = "Mean connectivity (log scale)", ylim = range(c(positive, settings$soft_threshold_min_connectivity)), main = "Connectivity")
for (v in names(colors)) {
  rows <- fit_table[fit_table$variant == v & fit_table$mean.k. > 0, ]
  lines(rows$Power, rows$mean.k., type = "b", pch = 16, col = colors[[v]])
}
abline(h = settings$soft_threshold_min_connectivity, lty = 2, col = "#888888"); abline(v = choice$power, lty = 3, col = "#D55E00")
mtext(paste("Common power:", choice$power, "|", choice$reason), side = 1, outer = TRUE, line = 0.5, cex = 0.8)
invisible(grDevices::dev.off())
