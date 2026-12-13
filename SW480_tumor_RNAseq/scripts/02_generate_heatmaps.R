# Heatmaps for the selected genes displayed in the manuscript.
# Run after scripts/01_differential_expression.R:
#   source("scripts/02_generate_heatmaps.R")

if (!requireNamespace("pheatmap", quietly = TRUE)) {
  stop("Install pheatmap first: install.packages('pheatmap')")
}

fpkm_file <- "data/expression/FPKM_matrix.csv"
metadata_file <- "metadata/sample_metadata.csv"
annotation_file <- "data/annotation/gene_annotation.csv"
if (!all(file.exists(c(fpkm_file, metadata_file, annotation_file)))) {
  stop("Required input files are missing. Run this script from the repository root.")
}

fpkm_df <- read.csv(fpkm_file, check.names = FALSE, stringsAsFactors = FALSE)
meta <- read.csv(metadata_file, stringsAsFactors = FALSE)
ann <- read.csv(annotation_file, stringsAsFactors = FALSE)
rownames(fpkm_df) <- fpkm_df$gene_id
fpkm_df$gene_id <- NULL
fpkm <- as.matrix(fpkm_df[, meta$sample_id, drop = FALSE])
storage.mode(fpkm) <- "numeric"
if (anyNA(fpkm) || any(fpkm < 0)) stop("FPKM values must be non-negative and non-missing.")

ann_col <- data.frame(Group = factor(meta$group_label,
  levels = c("Mock-DC", "CARDF-DC", "G12V-DC", "CARV-DC")))
rownames(ann_col) <- meta$sample_id

plot_selected_heatmap <- function(list_file, sample_ids, output_file, title_text) {
  genes <- read.csv(list_file, stringsAsFactors = FALSE)
  genes <- genes[order(genes$order), , drop = FALSE]
  missing <- setdiff(genes$gene_id, rownames(fpkm))
  if (length(missing)) stop("Selected gene IDs are missing from FPKM matrix: ", paste(missing, collapse = ", "))
  mat <- log2(fpkm[genes$gene_id, sample_ids, drop = FALSE] + 1)
  mat_z <- t(scale(t(mat)))
  mat_z[!is.finite(mat_z)] <- 0
  rownames(mat_z) <- genes$gene_symbol
  ann <- ann_col[sample_ids, , drop = FALSE]
  out_dir <- "results/heatmaps"
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  pheatmap::pheatmap(
    mat_z,
    scale = "none",
    annotation_col = ann,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    show_rownames = TRUE,
    fontsize = 8,
    fontsize_row = 8,
    main = title_text,
    filename = file.path(out_dir, output_file),
    width = 10,
    height = max(6, min(14, 3 + nrow(mat_z) * 0.22))
  )
}

# Four-group selected-gene heatmap.
plot_selected_heatmap(
  "data/gene_lists/FOUR_GROUP_HEATMAP_selected_genes.csv",
  meta$sample_id,
  "FOUR_GROUP_selected_genes_heatmap.pdf",
  "Selected genes across four DC treatment groups"
)

# Pairwise selected-gene heatmaps; comparator samples precede CARV-DC samples.
carv_vs_cardf <- meta$sample_id[meta$group_label %in% c("CARDF-DC", "CARV-DC")]
carv_vs_g12v <- meta$sample_id[meta$group_label %in% c("G12V-DC", "CARV-DC")]
plot_selected_heatmap(
  "data/gene_lists/CARV_vs_CARDF_selected_genes.csv",
  carv_vs_cardf,
  "CARV_vs_CARDF_selected_genes_heatmap.pdf",
  "CARV-DC vs CARDF-DC: selected genes"
)
plot_selected_heatmap(
  "data/gene_lists/CARV_vs_G12V_selected_genes.csv",
  carv_vs_g12v,
  "CARV_vs_G12V_selected_genes_heatmap.pdf",
  "CARV-DC vs G12V-DC: selected genes"
)

# Report whether each figure-selected gene passes the stated DEG threshold.
status_dir <- "results/differential_expression"
status_tables <- list()
for (comparison in c("CARV_vs_CARDF", "CARV_vs_G12V")) {
  list_file <- file.path("data/gene_lists", paste0(comparison, "_selected_genes.csv"))
  deg_file <- file.path(status_dir, paste0("DEG_", comparison, "_all_genes.csv"))
  if (file.exists(deg_file)) {
    selected <- read.csv(list_file, stringsAsFactors = FALSE)
    deg <- read.csv(deg_file, stringsAsFactors = FALSE)
    joined <- merge(selected, deg[, c("gene_id", "log2FoldChange", "pvalue", "padj")],
                    by = "gene_id", all.x = TRUE, sort = FALSE)
    joined$passes_DEG_filter <- !is.na(joined$padj) & joined$padj < 0.05 & abs(joined$log2FoldChange) > 0.5
    joined$comparison_code <- comparison
    status_tables[[comparison]] <- joined
  }
}
if (length(status_tables)) {
  status <- do.call(rbind, status_tables)
  write.csv(status, "results/heatmaps/figure_selected_gene_DEG_status.csv", row.names = FALSE)
}

writeLines(capture.output(utils::sessionInfo()), "results/heatmaps/sessionInfo.txt")
message("Selected-gene heatmaps were written to results/heatmaps/.")
