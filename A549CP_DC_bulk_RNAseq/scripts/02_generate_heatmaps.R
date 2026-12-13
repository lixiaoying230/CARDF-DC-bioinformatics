# Generate the three manuscript heatmaps from provider-supplied FPKM values.
# Run from the repository root after scripts/01_prepare_and_extract.R:
#   source("scripts/02_generate_heatmaps.R")

if (!requireNamespace("pheatmap", quietly = TRUE)) {
  stop("Package 'pheatmap' is required. Install it with install.packages('pheatmap').")
}

fpkm_file <- "data/expression/FPKM_matrix.csv"
annotation_file <- "data/annotation/gene_annotation.csv"
metadata_file <- "metadata/sample_metadata.csv"
if (!all(file.exists(c(fpkm_file, annotation_file, metadata_file)))) {
  stop("Run scripts/01_prepare_and_extract.R before generating heatmaps.")
}

fpkm_df <- read.csv(fpkm_file, check.names = FALSE, stringsAsFactors = FALSE)
annotation <- read.csv(annotation_file, stringsAsFactors = FALSE)
meta <- read.csv(metadata_file, stringsAsFactors = FALSE)
rownames(fpkm_df) <- fpkm_df$gene_id
fpkm_df$gene_id <- NULL
colnames(fpkm_df) <- sub("_fpkm$", "", colnames(fpkm_df))
fpkm <- as.matrix(fpkm_df)
storage.mode(fpkm) <- "numeric"
if (anyNA(fpkm) || any(fpkm < 0)) stop("FPKM matrix contains missing or negative values.")

sample_order <- meta$sample_id
if (!all(sample_order %in% colnames(fpkm))) stop("Sample metadata and FPKM columns do not match.")
fpkm <- fpkm[, sample_order, drop = FALSE]
ann_col <- data.frame(Group = factor(meta$group_label,
  levels = c("Mock-DC", "CARD-DC", "CARF-DC", "CARDF-DC")))
rownames(ann_col) <- meta$sample_id
symbol_by_id <- setNames(as.character(annotation$gene_name), annotation$gene_id)

plot_heatmap <- function(gene_ids, sample_ids, output_file, title_text,
                         cluster_rows = TRUE, show_rownames = TRUE) {
  gene_ids <- unique(as.character(gene_ids))
  gene_ids <- gene_ids[!is.na(gene_ids) & nzchar(gene_ids)]
  gene_ids <- intersect(gene_ids, rownames(fpkm))
  if (length(gene_ids) < 2) stop("Fewer than two genes are available for ", output_file)
  mat <- log2(fpkm[gene_ids, sample_ids, drop = FALSE] + 1)
  mat <- t(scale(t(mat)))
  mat[!is.finite(mat)] <- 0
  labels <- unname(symbol_by_id[rownames(mat)])
  labels[is.na(labels) | labels == ""] <- rownames(mat)[is.na(labels) | labels == ""]
  ann <- ann_col[sample_ids, , drop = FALSE]
  out_dir <- "results/heatmaps"
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  pheatmap::pheatmap(
    mat, scale = "none", annotation_col = ann,
    cluster_rows = cluster_rows, cluster_cols = FALSE,
    labels_row = labels, show_rownames = show_rownames,
    fontsize = 8, fontsize_row = if (nrow(mat) > 40) 5 else 8,
    main = title_text,
    filename = file.path(out_dir, output_file),
    width = 10, height = max(6, min(18, 3 + nrow(mat) * 0.15))
  )
}

# Four-group selected-gene heatmap (25 genes transcribed from the supplied figure).
selected_file <- "data/gene_lists/FOUR_GROUP_HEATMAP_selected_genes.csv"
selected <- read.csv(selected_file, stringsAsFactors = FALSE)
selected <- selected[order(selected$order), , drop = FALSE]
plot_heatmap(selected$gene_id, sample_order,
             "four_group_selected_genes.pdf", "Selected genes across four DC groups",
             cluster_rows = FALSE, show_rownames = TRUE)

# Significant DEG heatmaps for CARD-DC vs Mock-DC and CARF-DC vs Mock-DC.
heatmap_specs <- list(
  DECvsMK = list(file = "data/gene_lists/DEGs_DECvsMK_for_heatmap_padj_lt0.05_absLFC_gt1.csv",
                 samples = meta$sample_id[meta$group_code %in% c("MK", "DEC")],
                 output = "CARD_DC_vs_Mock_DC_DEGs.pdf", title = "CARD-DC vs Mock-DC"),
  FCvsMK = list(file = "data/gene_lists/DEGs_FCvsMK_for_heatmap_padj_lt0.05_absLFC_gt1.csv",
                samples = meta$sample_id[meta$group_code %in% c("MK", "FC")],
                output = "CARF_DC_vs_Mock_DC_DEGs.pdf", title = "CARF-DC vs Mock-DC")
)
for (nm in names(heatmap_specs)) {
  spec <- heatmap_specs[[nm]]
  gene_tab <- read.csv(spec$file, stringsAsFactors = FALSE)
  plot_heatmap(gene_tab$gene_id, spec$samples, spec$output, spec$title,
               cluster_rows = TRUE, show_rownames = TRUE)
}

writeLines(capture.output(utils::sessionInfo()), "results/heatmaps/sessionInfo.txt")
message("All three heatmaps were written to results/heatmaps/.")
