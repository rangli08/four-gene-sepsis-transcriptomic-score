#!/usr/bin/env Rscript

suppressPackageStartupMessages({library(data.table); library(limma)})

arg_value <- function(name, default) {
  args <- commandArgs(trailingOnly = TRUE); hit <- grep(paste0("^", name, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^", name, "="), "", hit[1]) else default
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
default_root <- normalizePath(file.path(dirname(script), "..", ".."), mustWork = TRUE)
input_root <- normalizePath(arg_value("--input-root", default_root), mustWork = TRUE)
output_root <- normalizePath(arg_value("--output-root", default_root), mustWork = TRUE)
processed <- file.path(output_root, "02_processed_data")
out <- file.path(output_root, "04_results", "differential_expression")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

make_design <- function(cohort, metadata) {
  metadata[, case := as.numeric(primary_label)]
  if (cohort == "GSE131761") {
    metadata[, `:=`(batch = factor(batch_proxy), age = as.numeric(age_years) - mean(as.numeric(age_years)), sex = factor(sex_harmonised))]
    design <- model.matrix(~ case + batch + age + sex, metadata)
    label <- "case + title-derived batch proxy + age + sex"
  } else if (cohort == "GSE134347") {
    metadata[, `:=`(age = as.numeric(age_years) - mean(as.numeric(age_years)), sex = factor(sex_harmonised))]
    design <- model.matrix(~ case + age + sex, metadata)
    label <- "case + age + sex"
  } else {
    design <- model.matrix(~ case, metadata); label <- "case"
  }
  if (qr(design)$rank != ncol(design)) stop(cohort, ": rank-deficient design")
  list(metadata = metadata, design = design, label = label)
}

summaries <- list()
for (cohort in c("GSE131761", "GSE134347", "GSE74224")) {
  message("[limma] ", cohort)
  table <- fread(file.path(processed, paste0(cohort, "_gene_expression.csv.gz")), check.names = FALSE)
  genes <- table[[1]]; expression <- as.matrix(table[, -1]); storage.mode(expression) <- "double"; rownames(expression) <- genes
  metadata <- fread(file.path(processed, paste0(cohort, "_metadata.csv")))
  if (!identical(colnames(expression), metadata$gsm)) stop(cohort, ": expression/metadata order mismatch")
  model <- make_design(cohort, metadata)
  fit <- eBayes(lmFit(expression, model$design), trend = TRUE, robust = TRUE)
  result <- as.data.table(topTable(fit, coef = "case", number = Inf, sort.by = "none"), keep.rownames = "gene_symbol")
  case_index <- match("case", colnames(fit$coefficients)); correction <- 1 - 3 / (4 * fit$df.residual - 1)
  result[, `:=`(
    adjusted_standardized_effect = fit$coefficients[, case_index] / fit$sigma * correction,
    adjusted_standardized_se = fit$stdev.unscaled[, case_index] * correction,
    residual_sd = fit$sigma,
    case_mean = rowMeans(expression[, metadata$primary_label == 1, drop = FALSE]),
    control_mean = rowMeans(expression[, metadata$primary_label == 0, drop = FALSE]),
    case_sd = apply(expression[, metadata$primary_label == 1, drop = FALSE], 1, sd),
    control_sd = apply(expression[, metadata$primary_label == 0, drop = FALSE], 1, sd),
    cohort = cohort, model = model$label
  )]
  setcolorder(result, c("cohort", "model", "gene_symbol", setdiff(names(result), c("cohort", "model", "gene_symbol"))))
  fwrite(result, file.path(out, paste0(cohort, "_gene_limma.tsv")), sep = "\t", na = "")
  summaries[[cohort]] <- data.table(cohort, model = model$label, n = ncol(expression),
                                    n_case = sum(metadata$primary_label == 1), n_control = sum(metadata$primary_label == 0),
                                    n_genes = nrow(expression), n_fdr_005 = sum(result$adj.P.Val < .05))
}
fwrite(rbindlist(summaries), file.path(out, "differential_summary.csv"), sep = ",")

