# Differential expression analysis for the two manuscript contrasts.
# Run from the repository root:
#   source("scripts/01_differential_expression.R")

suppressPackageStartupMessages(library(DESeq2))

counts_file <- "data/expression/gene_counts.csv"
metadata_file <- "metadata/sample_metadata.csv"
annotation_file <- "data/annotation/gene_annotation.csv"
if (!all(file.exists(c(counts_file, metadata_file, annotation_file)))) {
  stop("Required input files are missing. Run this script from the repository root.")
}

counts_df <- read.csv(counts_file, check.names = FALSE, stringsAsFactors = FALSE)
meta <- read.csv(metadata_file, stringsAsFactors = FALSE)
ann <- read.csv(annotation_file, stringsAsFactors = FALSE)

if (anyDuplicated(counts_df$gene_id)) stop("gene_id values must be unique.")
if (!all(meta$sample_id %in% colnames(counts_df))) stop("Sample metadata does not match count-matrix columns.")
if (nrow(meta) != 12L || any(table(meta$group_label) != 3L)) {
  stop("Expected 12 samples with three biological replicates in each of four groups.")
}

count_mat <- as.matrix(counts_df[, meta$sample_id, drop = FALSE])
if (anyNA(count_mat) || any(count_mat < 0) || any(count_mat != round(count_mat))) {
  stop("The count matrix must contain non-negative integer counts.")
}
storage.mode(count_mat) <- "integer"
rownames(count_mat) <- counts_df$gene_id

meta$group_label <- factor(meta$group_label,
  levels = c("Mock-DC", "CARDF-DC", "G12V-DC", "CARV-DC"))
rownames(meta) <- meta$sample_id
meta <- meta[meta$sample_id %in% colnames(count_mat), , drop = FALSE]
count_mat <- count_mat[, rownames(meta), drop = FALSE]

# DESeq2 uses its standard size-factor and dispersion estimation and Wald test.
dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = meta,
  design = ~ group_label
)
dds <- DESeq2::DESeq(dds)

out_dir <- "results/differential_expression"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

contrast_specs <- list(
  CARV_vs_CARDF = c("group_label", "CARV-DC", "CARDF-DC"),
  CARV_vs_G12V  = c("group_label", "CARV-DC", "G12V-DC")
)

for (comparison in names(contrast_specs)) {
  res <- DESeq2::results(dds, contrast = contrast_specs[[comparison]], alpha = 0.05)
  res_df <- as.data.frame(res)
  res_df$gene_id <- rownames(res_df)
  res_df <- merge(res_df, ann[, c("gene_id", "gene_name")], by = "gene_id", all.x = TRUE, sort = FALSE)
  res_df <- res_df[, c("gene_id", "gene_name", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
  res_df <- res_df[order(res_df$padj, na.last = TRUE), , drop = FALSE]
  write.csv(res_df, file.path(out_dir, paste0("DEG_", comparison, "_all_genes.csv")), row.names = FALSE)

  significant <- res_df[!is.na(res_df$padj) & res_df$padj < 0.05 &
                          !is.na(res_df$log2FoldChange) & abs(res_df$log2FoldChange) > 0.5, , drop = FALSE]
  upregulated <- res_df[!is.na(res_df$padj) & res_df$padj < 0.05 &
                          !is.na(res_df$log2FoldChange) & res_df$log2FoldChange > 0.5, , drop = FALSE]
  write.csv(significant, file.path(out_dir, paste0("DEGs_", comparison, "_padj_lt0.05_absLFC_gt0.5.csv")), row.names = FALSE)
  write.csv(upregulated, file.path(out_dir, paste0("Upregulated_", comparison, "_padj_lt0.05_LFC_gt0.5.csv")), row.names = FALSE)
}

writeLines(capture.output(utils::sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
writeLines(c(
  paste("Analysis date:", Sys.Date()),
  paste("DESeq2 version:", as.character(utils::packageVersion("DESeq2"))),
  "Design: ~ group_label",
  "Contrasts: CARV-DC vs CARDF-DC; CARV-DC vs G12V-DC",
  "DEG heatmap gene filter: adjusted p < 0.05 and |log2FoldChange| > 0.5",
  "KEGG input gene filter: adjusted p < 0.05 and log2FoldChange > 0.5"
), file.path(out_dir, "run_metadata.txt"))
message("Differential-expression analysis completed. Results are in results/differential_expression/.")
