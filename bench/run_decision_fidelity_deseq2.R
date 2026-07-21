#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(DESeq2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("usage: run_decision_fidelity_deseq2.R COUNTS.tsv DESIGN.tsv OUTPUT.tsv")
}

counts_path <- args[[1]]
design_path <- args[[2]]
output_path <- args[[3]]

counts_table <- read.delim(
  counts_path,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
design <- read.delim(
  design_path,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!"gene_id" %in% colnames(counts_table)) {
  stop("counts table must contain gene_id")
}
if (!all(c("sample_id", "condition") %in% colnames(design))) {
  stop("design table must contain sample_id and condition")
}
if (!all(design$sample_id %in% colnames(counts_table))) {
  stop("every design sample_id must be a counts column")
}
if (!all(c("A", "B") %in% design$condition)) {
  stop("design must contain conditions A and B")
}

gene_ids <- counts_table$gene_id
count_matrix <- as.matrix(counts_table[, design$sample_id, drop = FALSE])
rownames(count_matrix) <- gene_ids
storage.mode(count_matrix) <- "numeric"
count_matrix[!is.finite(count_matrix) | count_matrix < 0] <- 0
count_matrix <- round(count_matrix)

design$condition <- relevel(factor(design$condition), ref = "A")
rownames(design) <- design$sample_id

nonzero <- rowSums(count_matrix) > 0
result <- data.frame(
  gene_id = gene_ids,
  baseMean = 0,
  log2FoldChange = 0,
  lfcSE = NA_real_,
  stat = NA_real_,
  pvalue = 1,
  padj = 1,
  stringsAsFactors = FALSE
)

if (sum(nonzero) >= 2) {
  dds <- DESeqDataSetFromMatrix(
    countData = count_matrix[nonzero, , drop = FALSE],
    colData = design,
    design = ~ condition
  )
  fit <- tryCatch(
    DESeq(dds, quiet = TRUE, fitType = "parametric"),
    error = function(error) {
      message("parametric fit failed; retrying mean fit: ", conditionMessage(error))
      DESeq(dds, quiet = TRUE, fitType = "mean")
    }
  )
  values <- as.data.frame(results(fit, contrast = c("condition", "B", "A")))
  values$gene_id <- rownames(values)
  match_index <- match(result$gene_id, values$gene_id)
  present <- !is.na(match_index)
  result[present, c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")] <-
    values[match_index[present], c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
}

result$log2FoldChange[!is.finite(result$log2FoldChange)] <- 0
result$pvalue[is.na(result$pvalue)] <- 1
result$padj[is.na(result$padj)] <- 1
write.table(
  result,
  file = output_path,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
