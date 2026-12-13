# Prepare matrices, provider-exported differential-expression tables, and manuscript gene lists.
# Run from the repository root:
#   source("scripts/01_prepare_and_extract.R")

source_file <- "data/source/novogene_combined_expression_DEG_table_original.csv"
if (!file.exists(source_file)) stop("Missing provider export: ", source_file)

x <- read.csv(source_file, check.names = FALSE, stringsAsFactors = FALSE,
              na.strings = c("", "NA", "<nil>"))

group_map <- c(MK = "Mock-DC", DEC = "CARD-DC", FC = "CARF-DC", DF = "CARDF-DC")
sample_ids <- c(paste0("MK", 1:3), paste0("DEC", 1:3), paste0("FC", 1:3), paste0("DF", 1:3))
count_cols <- paste0(sample_ids, "_count")
fpkm_cols <- paste0(sample_ids, "_fpkm")
comparison_cols <- c(
  "FCvsMK_FC", "FCvsMK_MK", "FCvsMK_log2FoldChange", "FCvsMK_pvalue", "FCvsMK_padj",
  "DECvsMK_DEC", "DECvsMK_MK", "DECvsMK_log2FoldChange", "DECvsMK_pvalue", "DECvsMK_padj",
  "DFvsMK_DF", "DFvsMK_MK", "DFvsMK_log2FoldChange", "DFvsMK_pvalue", "DFvsMK_padj",
  "DFvsFC_DF", "DFvsFC_FC", "DFvsFC_log2FoldChange", "DFvsFC_pvalue", "DFvsFC_padj",
  "DFvsDEC_DF", "DFvsDEC_DEC", "DFvsDEC_log2FoldChange", "DFvsDEC_pvalue", "DFvsDEC_padj"
)
required <- c("gene_id", "gene_name", count_cols, fpkm_cols, comparison_cols)
missing_cols <- setdiff(required, names(x))
if (length(missing_cols)) stop("Missing columns in provider export: ", paste(missing_cols, collapse = ", "))

numeric_cols <- c(count_cols, fpkm_cols, comparison_cols)
for (nm in numeric_cols) x[[nm]] <- suppressWarnings(as.numeric(as.character(x[[nm]])))

out_dirs <- c("data/expression", "data/annotation", "data/differential_expression",
              "data/gene_lists", "metadata")
for (d in out_dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)

write.csv(x[, c("gene_id", count_cols)], "data/expression/gene_counts.csv", row.names = FALSE, na = "")
write.csv(x[, c("gene_id", fpkm_cols)], "data/expression/FPKM_matrix.csv", row.names = FALSE, na = "")
annotation_cols <- intersect(c("gene_id", "gene_name", "gene_chr", "gene_start", "gene_end",
                                "gene_strand", "gene_length", "gene_biotype", "gene_description", "Family"), names(x))
write.csv(x[, annotation_cols], "data/annotation/gene_annotation.csv", row.names = FALSE, na = "")

sample_metadata <- do.call(rbind, lapply(names(group_map), function(g) {
  data.frame(sample_id = paste0(g, 1:3), group_code = g,
             group_label = unname(group_map[g]), biological_replicate = 1:3,
             stringsAsFactors = FALSE)
}))
write.csv(sample_metadata, "metadata/sample_metadata.csv", row.names = FALSE)

comparison_specs <- list(
  FCvsMK = c("FCvsMK_FC", "FCvsMK_MK", "FCvsMK_log2FoldChange", "FCvsMK_pvalue", "FCvsMK_padj"),
  DECvsMK = c("DECvsMK_DEC", "DECvsMK_MK", "DECvsMK_log2FoldChange", "DECvsMK_pvalue", "DECvsMK_padj"),
  DFvsMK = c("DFvsMK_DF", "DFvsMK_MK", "DFvsMK_log2FoldChange", "DFvsMK_pvalue", "DFvsMK_padj"),
  DFvsFC = c("DFvsFC_DF", "DFvsFC_FC", "DFvsFC_log2FoldChange", "DFvsFC_pvalue", "DFvsFC_padj"),
  DFvsDEC = c("DFvsDEC_DF", "DFvsDEC_DEC", "DFvsDEC_log2FoldChange", "DFvsDEC_pvalue", "DFvsDEC_padj")
)
manifest <- data.frame(
  comparison_code = c("DECvsMK", "FCvsMK", "DFvsDEC", "DFvsFC", "DFvsMK"),
  numerator_group = c("CARD-DC", "CARF-DC", "CARDF-DC", "CARDF-DC", "CARDF-DC"),
  denominator_group = c("Mock-DC", "Mock-DC", "CARD-DC", "CARF-DC", "Mock-DC"),
  stringsAsFactors = FALSE
)
write.csv(manifest, "metadata/comparison_manifest.csv", row.names = FALSE)

for (nm in names(comparison_specs)) {
  cols <- comparison_specs[[nm]]
  keep <- c("gene_id", "gene_name", cols, intersect(c("gene_biotype", "gene_description"), names(x)))
  write.csv(x[, keep, drop = FALSE],
            file.path("data/differential_expression", paste0("DEG_", nm, "_provider_export.csv")),
            row.names = FALSE, na = "")
}

write_gene_list <- function(comp, mode, filename) {
  cols <- comparison_specs[[comp]]
  z <- x[, c("gene_id", "gene_name", cols), drop = FALSE]
  lfc <- z[[paste0(comp, "_log2FoldChange")]]
  p <- z[[paste0(comp, "_pvalue")]]
  padj <- z[[paste0(comp, "_padj")]]
  if (mode == "heatmap") {
    keep <- !is.na(padj) & !is.na(lfc) & padj < 0.05 & abs(lfc) > 1
    ord <- order(padj[keep])
  } else if (mode == "up_padj") {
    keep <- !is.na(padj) & !is.na(lfc) & padj < 0.05 & lfc > 1
    ord <- order(padj[keep])
  } else if (mode == "up_pvalue") {
    keep <- !is.na(p) & !is.na(lfc) & p < 0.05 & lfc > 1
    ord <- order(p[keep])
  } else stop("Unknown filter mode: ", mode)
  z <- z[keep, , drop = FALSE]
  z <- z[ord, , drop = FALSE]
  write.csv(z, file.path("data/gene_lists", filename), row.names = FALSE, na = "")
}

write_gene_list("DECvsMK", "heatmap", "DEGs_DECvsMK_for_heatmap_padj_lt0.05_absLFC_gt1.csv")
write_gene_list("FCvsMK", "heatmap", "DEGs_FCvsMK_for_heatmap_padj_lt0.05_absLFC_gt1.csv")
write_gene_list("DFvsDEC", "up_padj", "upregulated_genes_DFvsDEC_for_KEGG_padj_lt0.05_LFC_gt1.csv")
write_gene_list("DFvsFC", "up_padj", "upregulated_genes_DFvsFC_for_KEGG_padj_lt0.05_LFC_gt1.csv")
write_gene_list("DECvsMK", "up_pvalue", "upregulated_genes_DECvsMK_for_KEGG_p_lt0.05_LFC_gt1.csv")
write_gene_list("FCvsMK", "up_pvalue", "upregulated_genes_FCvsMK_for_KEGG_p_lt0.05_LFC_gt1.csv")

# The 25 genes shown in the four-group heatmap supplied with the manuscript figures.
selected_symbols <- c("CD80", "CD86", "CD83", "CD40", "CCR7", "TNFSF4", "TNFSF9", "TNF",
                      "IL1A", "IL1B", "IL6", "IL12A", "IL12B", "IL18", "CCL2", "CCL4", "CCL5",
                      "CXCL8", "CXCL10", "CXCL11", "IL10", "PDCD1LG2", "VSIR", "LILRB1", "LILRB2")
selected <- do.call(rbind, lapply(seq_along(selected_symbols), function(i) {
  hit <- x[x$gene_name == selected_symbols[i], c("gene_id", "gene_name"), drop = FALSE]
  if (nrow(hit) != 1) stop("Expected one source row for selected heatmap gene: ", selected_symbols[i])
  data.frame(order = i, gene_id = hit$gene_id, gene_symbol = hit$gene_name,
             stringsAsFactors = FALSE)
}))
write.csv(selected, "data/gene_lists/FOUR_GROUP_HEATMAP_selected_genes.csv", row.names = FALSE)

message("Data preparation completed for 12 samples: MK=Mock-DC; DEC=CARD-DC; FC=CARF-DC; DF=CARDF-DC.")
