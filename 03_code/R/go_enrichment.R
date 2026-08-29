#!/usr/bin/env Rscript

suppressPackageStartupMessages({library(data.table); library(AnnotationDbi); library(org.Hs.eg.db); library(GO.db)})

arg_value <- function(name, default) {
  args <- commandArgs(trailingOnly = TRUE); hit <- grep(paste0("^", name, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^", name, "="), "", hit[1]) else default
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- normalizePath(arg_value("--output-root", file.path(dirname(script), "..", "..")), mustWork = TRUE)
meta <- fread(file.path(root, "04_results", "meta_analysis", "complete_case_random_effects.tsv"))
candidates <- fread(file.path(root, "04_results", "meta_analysis", "strict_reproducible_candidates.tsv"))
out <- file.path(root, "04_results", "pathway_enrichment"); dir.create(out, recursive = TRUE, showWarnings = FALSE)

universe <- unique(meta$gene_symbol)
mapping <- unique(as.data.table(suppressMessages(select(org.Hs.eg.db, universe, "GO", "SYMBOL")))[ONTOLOGY == "BP" & !is.na(GO), .(gene_symbol = SYMBOL, go_id = GO)])
sets <- mapping[, .(genes = list(unique(gene_symbol)), term_size = uniqueN(gene_symbol)), by = go_id][term_size >= 10 & term_size <= 500]
term_name <- function(id) {term <- GOTERM[[id]]; if (is.null(term)) NA_character_ else Term(term)}

test_direction <- function(selected, direction) {
  selected <- intersect(selected, universe); n <- length(selected)
  result <- sets[, {
    overlap <- intersect(selected, genes[[1]]); size <- length(genes[[1]])
    list(term = term_name(go_id), universe_size = length(universe), selected_size = n, term_size = size,
         overlap_size = length(overlap), p_value = phyper(length(overlap) - 1, size, length(universe) - size, n, lower.tail = FALSE),
         overlap_genes = paste(sort(overlap), collapse = ";"))
  }, by = go_id]
  result[, `:=`(direction = direction, fdr = p.adjust(p_value, "BH"))]
  setorder(result, fdr, -overlap_size); result
}
up <- test_direction(candidates[effect_random > 0, gene_symbol], "up_in_sepsis")
down <- test_direction(candidates[effect_random < 0, gene_symbol], "down_in_sepsis")
fwrite(rbindlist(list(up, down)), file.path(out, "go_bp_overrepresentation.tsv"), sep = "\t", na = "")
