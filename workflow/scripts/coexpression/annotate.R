# Gene annotation of the frozen modules and GO biological-process over-representation of each non-grey module
# (as in the co-author's earlier analysis). Offline: org.Hs.eg.db and GO.db of the image.
# Mapping: Ensembl ids (ENSG...) by ENSEMBL, positive integers by ENTREZID, anything else by exact SYMBOL; a gene with
# several Entrez ids, or an Entrez id in two modules, is kept in the table but left out of the test.
# Test: hypergeometric, universe = all mapped eligible genes (grey included), GO BP terms with propagated ancestors
# whose size in the universe lies in [go_minimum_term_size, go_maximum_term_size]; BH over all module x term tests.
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "wgcna.R"))
options(stringsAsFactors = FALSE, warn = 1)

identifiers <- function(input) {
  input$gene <- as.character(input$gene)
  input$module <- as.numeric(input$module)
  if (anyNA(input$module) || any(input$module < 0 | input$module != floor(input$module)) || anyDuplicated(input$gene) ||
      !identical(input$module_id, ifelse(input$module == 0, "Grey", paste0("M", input$module)))) stop("frozen gene table is inconsistent")
  ensembl <- grepl("^ENSG[0-9]+(?:\\.[0-9]+)?$", input$gene, perl = TRUE)
  entrez <- grepl("^[1-9][0-9]*$", input$gene)
  input$identifier_type <- ifelse(ensembl, "ENSEMBL", ifelse(entrez, "ENTREZID", "SYMBOL"))
  input$lookup_id <- ifelse(ensembl, sub("\\.[0-9]+$", "", input$gene), input$gene)
  input$lookup_normalization <- ifelse(input$lookup_id != input$gene, "ensembl_version_removed_for_lookup_only", "none")
  input
}

query_identifiers <- function(input, db) {
  parts <- list()
  for (type in sort(unique(input$identifier_type))) {
    valid <- intersect(unique(input$lookup_id[input$identifier_type == type]), AnnotationDbi::keys(db, keytype = type))
    if (!length(valid)) next
    found <- suppressMessages(AnnotationDbi::select(db, keys = valid, keytype = type,
                                                    columns = setdiff(c("ENTREZID", "SYMBOL", "GENENAME"), type)))
    parts[[length(parts) + 1L]] <- data.frame(identifier_type = type, lookup_id = as.character(found[[type]]),
      entrez_id = as.character(found$ENTREZID), symbol = as.character(found$SYMBOL), gene_name = as.character(found$GENENAME))
  }
  if (!length(parts)) return(data.frame(identifier_type = character(), lookup_id = character(), entrez_id = character(),
                                        symbol = character(), gene_name = character()))
  unique(do.call(rbind, parts))
}

resolve_annotations <- function(input, mappings) {
  fields <- c("identifier_type", "lookup_id", "entrez_id", "symbol", "gene_name")
  input$.source_order <- seq_len(nrow(input))
  out <- merge(input, unique(mappings[, fields]), by = c("identifier_type", "lookup_id"), all.x = TRUE, sort = FALSE)
  out <- out[order(out$.source_order, out$entrez_id, out$symbol, out$gene_name, na.last = TRUE), ]
  out$entrez_id[!is.na(out$entrez_id) & !nzchar(out$entrez_id)] <- NA_character_
  counts <- vapply(split(out$entrez_id, out$gene), function(x) length(unique(x[!is.na(x)])), integer(1))
  out$n_entrez_matches <- unname(counts[out$gene])
  out$mapping_status <- ifelse(out$n_entrez_matches == 0L, "unmapped",
    ifelse(out$n_entrez_matches == 1L, "unique_entrez", "ambiguous_entrez"))
  unique_rows <- out[out$mapping_status == "unique_entrez" & !is.na(out$entrez_id), ]
  modules_per_entrez <- vapply(split(unique_rows$module, unique_rows$entrez_id), function(x) length(unique(x)), integer(1))
  conflict_ids <- names(modules_per_entrez)[modules_per_entrez > 1L]
  out$ora_eligible <- out$mapping_status == "unique_entrez" & !is.na(out$entrez_id) & !out$entrez_id %in% conflict_ids
  out$ora_exclusion_reason <- ifelse(out$mapping_status == "unmapped", "unmapped_identifier",
    ifelse(out$mapping_status == "ambiguous_entrez", "multiple_entrez_matches",
    ifelse(out$entrez_id %in% conflict_ids, "entrez_assigned_to_multiple_frozen_modules", "none")))
  out$.source_order <- NULL
  rownames(out) <- NULL
  out
}

bp_ora <- function(annotations, go_pairs, modules, minimum_term_size, maximum_term_size) {
  universe <- sort(unique(annotations$entrez_id[annotations$ora_eligible]))
  universe <- universe[!is.na(universe)]
  pairs <- unique(go_pairs[!is.na(go_pairs$entrez_id) & !is.na(go_pairs$go_id) & go_pairs$entrez_id %in% universe,
                           c("entrez_id", "go_id")])
  term_genes <- split(as.character(pairs$entrez_id), as.character(pairs$go_id))
  term_sizes <- lengths(term_genes)
  term_genes <- term_genes[term_sizes >= minimum_term_size & term_sizes <= maximum_term_size]
  empty <- data.frame(module_id = character(), go_id = character(), universe_size = integer(),
    module_size_in_universe = integer(), term_size_in_universe = integer(), overlap_genes = integer(),
    expected_overlap = double(), fold_enrichment = double(), p_value = double(),
    q_bh_all_module_term_tests = double(), status = character())
  if (!length(universe) || !length(term_genes) || !length(modules)) return(empty)
  out <- do.call(rbind, lapply(modules, function(module) {
    members <- unique(annotations$entrez_id[annotations$ora_eligible & annotations$module_id == module])
    n <- length(members)
    K <- lengths(term_genes)
    k <- vapply(term_genes, function(x) sum(x %in% members), integer(1))
    expected <- n * K / length(universe)
    data.frame(module_id = module, go_id = names(term_genes), universe_size = length(universe),
      module_size_in_universe = n, term_size_in_universe = as.integer(K), overlap_genes = unname(k),
      expected_overlap = unname(expected), fold_enrichment = ifelse(expected > 0, k / expected, NA_real_),
      p_value = unname(stats::phyper(k - 1L, K, length(universe) - K, n, lower.tail = FALSE)),
      status = if (n) "tested" else "no_eligible_mapped_module_genes")
  }))
  out$q_bh_all_module_term_tests <- stats::p.adjust(out$p_value, method = "BH")
  out <- out[, names(empty)]
  rownames(out) <- NULL
  out
}

go_bp_pairs <- function(db, universe) {
  if (!length(universe)) return(data.frame(entrez_id = character(), go_id = character()))
  raw <- suppressMessages(AnnotationDbi::select(db, keys = universe, keytype = "ENTREZID", columns = c("GOALL", "ONTOLOGYALL")))
  raw <- raw[!is.na(raw$GOALL) & !is.na(raw$ONTOLOGYALL) & raw$ONTOLOGYALL == "BP", ]
  unique(data.frame(entrez_id = as.character(raw$ENTREZID), go_id = as.character(raw$GOALL)))
}

term_names <- function(go_db, go_ids) {
  ids <- intersect(unique(go_ids), AnnotationDbi::keys(go_db, keytype = "GOID"))
  if (!length(ids)) return(rep(NA_character_, length(go_ids)))
  titles <- suppressMessages(AnnotationDbi::select(go_db, keys = ids, keytype = "GOID", columns = "TERM"))
  if (anyDuplicated(titles$GOID)) stop("GO titles are not unique by GO identifier")
  as.character(titles$TERM[match(go_ids, titles$GOID)])
}

if (sys.nframe() == 0L) {
  rule <- load_rule()
  db <- get("org.Hs.eg.db", envir = asNamespace("org.Hs.eg.db"))
  frozen <- read_text_table(rule$input$frozen_gene_modules)
  input <- identifiers(frozen[, c("gene", "module_id", "module")])
  if (!any(input$module > 0)) stop("no frozen non-grey module to annotate")
  modules <- paste0("M", sort(unique(input$module[input$module > 0])))
  annotations <- resolve_annotations(input, query_identifiers(input, db))
  universe <- sort(unique(annotations$entrez_id[annotations$ora_eligible]))
  go <- go_bp_pairs(db, universe)
  ora <- bp_ora(annotations, go, modules, as.numeric(rule$params$go_minimum_term_size), as.numeric(rule$params$go_maximum_term_size))
  ora$term_name <- term_names(get("GO.db", envir = asNamespace("GO.db")), ora$go_id)
  genes <- unique(annotations[, c("gene", "module_id", "mapping_status", "ora_eligible")])
  annotated <- unique(go$entrez_id)
  coverage <- do.call(rbind, lapply(c(modules, if (any(input$module == 0)) "Grey"), function(module) {
    rows <- genes[genes$module_id == module, ]
    members <- unique(annotations$entrez_id[annotations$module_id == module & annotations$ora_eligible])
    data.frame(module_id = module, frozen_features = nrow(rows),
      unique_entrez_features = sum(rows$mapping_status == "unique_entrez"),
      ambiguous_features = sum(rows$mapping_status == "ambiguous_entrez"),
      unmapped_features = sum(rows$mapping_status == "unmapped"), ora_eligible_features = sum(rows$ora_eligible),
      ora_unique_entrez_genes = length(members), ora_entrez_with_bp_annotation = sum(members %in% annotated),
      ora_bp_annotation_fraction = if (length(members)) mean(members %in% annotated) else NA_real_)
  }))
  cat("genes", nrow(input), "| mapped eligible universe", length(universe), "| GO BP genes", length(annotated),
      "| tests", nrow(ora), "| BH q < 0.05:", sum(ora$q_bh_all_module_term_tests < 0.05), "\n")
  cat("org.Hs.eg.db", as.character(utils::packageVersion("org.Hs.eg.db")), "| GO.db", as.character(utils::packageVersion("GO.db")), "\n")
  print(coverage, row.names = FALSE)
  write_csv(annotations, rule$output$gene_annotation)
  write_csv(coverage, rule$output$coverage)
  write_csv(go, rule$output$go_membership)
  write_csv(ora, rule$output$enrichment)
}
