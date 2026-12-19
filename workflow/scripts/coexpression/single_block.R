# One batch-adjusted WGCNA network with all genes in a single block, at the power and settings of the blockwise
# network; only the maximum block size changes (as in the co-author's earlier analysis).
# This is the reference network that is validated, frozen and annotated downstream.
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "wgcna.R"))
options(stringsAsFactors = FALSE, warn = 1)
rule <- load_rule()
settings <- network_settings(rule$params)

adjusted <- read_people_matrix(rule$input$adjusted)
power <- as.integer(read_text_table(rule$input$power)$power)
stopifnot(length(power) == 1L, !is.na(power))
settings$max_block_size <- ncol(adjusted)
blocks <- setNames(rep(1L, ncol(adjusted)), colnames(adjusted))
cat("one block of", ncol(adjusted), "genes x", nrow(adjusted), "people | power", power, "| seed", settings$network_seed, "\n")
fit <- fit_wgcna_network(adjusted, blocks, power, settings)

sizes <- table(fit$colors)
sizes <- data.frame(module = as.integer(names(sizes)), genes = as.integer(sizes), is_unassigned = names(sizes) == "0")
print(sizes, row.names = FALSE)
write_csv(data.frame(gene = colnames(adjusted), block = 1L, module = unname(fit$colors), assigned_kME = unname(fit$kME)),
          rule$output$gene_modules)
write_csv(data.frame(participant_id = rownames(adjusted), fit$MEs, check.names = FALSE), rule$output$eigengenes)
write_csv(sizes, rule$output$module_sizes)

grDevices::png(rule$output$fig_dendrogram, width = 2400, height = 1000, res = 180)
index <- fit$blockGenes[[1L]]
WGCNA::plotDendroAndColors(fit$dendrograms[[1L]],
      cbind(WGCNA::labels2colors(fit$unmergedColors[index]), WGCNA::labels2colors(fit$colors[index])),
      groupLabels = c("Unmerged", "Final modules"), dendroLabels = FALSE, hang = 0.03, addGuide = TRUE,
      guideHang = 0.05, main = "Batch-adjusted expression | all genes in one block")
invisible(grDevices::dev.off())
