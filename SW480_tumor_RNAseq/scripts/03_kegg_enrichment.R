# KEGG over-representation analysis for CARV-DC relative to CARDF-DC and G12V-DC.
# Run after scripts/01_differential_expression.R:
#   source("scripts/03_kegg_enrichment.R")

required_pkgs <- c("clusterProfiler", "org.Hs.eg.db", "AnnotationDbi", "ggplot2")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("Install required packages: ", paste(missing_pkgs, collapse = ", "))
}

counts <- read.csv("data/expression/gene_counts.csv", check.names = FALSE, stringsAsFactors = FALSE)
ann <- read.csv("data/annotation/gene_annotation.csv", stringsAsFactors = FALSE)
pathway_reference <- read.csv("data/figure_reference/KEGG_pathways_reported_in_manuscript.csv", stringsAsFactors = FALSE)

count_mat <- as.matrix(counts[, setdiff(names(counts), "gene_id"), drop = FALSE])
storage.mode(count_mat) <- "numeric"
detected_ids <- counts$gene_id[rowSums(count_mat, na.rm = TRUE) > 0]
background_symbols <- unique(ann$gene_name[match(detected_ids, ann$gene_id)])
background_symbols <- background_symbols[!is.na(background_symbols) & nzchar(background_symbols) & background_symbols != "-"]

map_symbols <- function(symbols) {
  symbols <- unique(trimws(as.character(symbols)))
  symbols <- symbols[!is.na(symbols) & nzchar(symbols) & symbols != "-"]
  if (!length(symbols)) return(data.frame(SYMBOL = character(), ENTREZID = character()))
  mapped <- suppressMessages(suppressWarnings(
    clusterProfiler::bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID",
                          OrgDb = org.Hs.eg.db::org.Hs.eg.db, drop = TRUE)
  ))
  if (is.null(mapped) || !nrow(mapped)) return(data.frame(SYMBOL = character(), ENTREZID = character()))
  unique(mapped[, c("SYMBOL", "ENTREZID"), drop = FALSE])
}

background_map <- map_symbols(background_symbols)
background_entrez <- unique(background_map$ENTREZID)
if (length(background_entrez) < 10) stop("Too few background genes mapped to Entrez Gene IDs.")

out_dir <- "results/KEGG"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(background_map, file.path(out_dir, "KEGG_background_SYMBOL_to_ENTREZ.csv"), row.names = FALSE)

normalize_term <- function(x) tolower(gsub("[^a-z0-9]", "", x))
comparisons <- c("CARV_vs_CARDF", "CARV_vs_G12V")

for (comparison in comparisons) {
  input_file <- file.path("results/differential_expression",
    paste0("Upregulated_", comparison, "_padj_lt0.05_LFC_gt0.5.csv"))
  if (!file.exists(input_file)) stop("Run scripts/01_differential_expression.R first: ", input_file)
  gene_tab <- read.csv(input_file, stringsAsFactors = FALSE)
  input_map <- map_symbols(gene_tab$gene_name)
  write.csv(input_map, file.path(out_dir, paste0("KEGG_input_mapping_", comparison, ".csv")), row.names = FALSE)
  input_entrez <- unique(input_map$ENTREZID)
  if (length(input_entrez) < 2) {
    warning("Fewer than two upregulated genes mapped for ", comparison, "; skipping KEGG.")
    next
  }

  enrichment <- clusterProfiler::enrichKEGG(
    gene = input_entrez,
    universe = background_entrez,
    organism = "hsa",
    keyType = "ncbi-geneid",
    pvalueCutoff = 1,
    pAdjustMethod = "BH",
    qvalueCutoff = 1
  )
  result <- as.data.frame(enrichment)
  write.csv(result, file.path(out_dir, paste0("KEGG_", comparison, "_all_pathways.csv")), row.names = FALSE)

  if (nrow(result) == 0) {
    write.csv(result, file.path(out_dir, paste0("KEGG_", comparison, "_significant_padj_lt0.05.csv")), row.names = FALSE)
    next
  }
  significant <- result[!is.na(result$p.adjust) & result$p.adjust < 0.05, , drop = FALSE]
  write.csv(significant, file.path(out_dir, paste0("KEGG_", comparison, "_significant_padj_lt0.05.csv")), row.names = FALSE)

  target_terms <- pathway_reference$pathway_name[pathway_reference$comparison_code == comparison]
  matched <- significant[normalize_term(significant$Description) %in% normalize_term(target_terms), , drop = FALSE]
  write.csv(matched, file.path(out_dir, paste0("KEGG_", comparison, "_manuscript_panel_pathways.csv")), row.names = FALSE)

  if (nrow(matched) > 0) {
    ratio_parts <- strsplit(as.character(matched$GeneRatio), "/", fixed = TRUE)
    matched$GeneRatio_numeric <- vapply(ratio_parts, function(z) as.numeric(z[1]) / as.numeric(z[2]), numeric(1))
    matched$neglog10_pvalue <- -log10(pmax(matched$pvalue, .Machine$double.xmin))
    matched$Description <- factor(matched$Description,
      levels = rev(matched$Description[order(matched$GeneRatio_numeric)]))
    p <- ggplot2::ggplot(matched, ggplot2::aes(x = GeneRatio_numeric, y = Description)) +
      ggplot2::geom_point(ggplot2::aes(size = Count, colour = neglog10_pvalue)) +
      ggplot2::labs(title = comparison, x = "Gene ratio", y = NULL,
                    colour = expression(-log[10](p)), size = "Gene count") +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5),
                     axis.text.y = ggplot2::element_text(size = 9))
    ggplot2::ggsave(file.path(out_dir, paste0("KEGG_", comparison, "_manuscript_pathways.pdf")),
                    plot = p, width = 9, height = max(4, 0.35 * nrow(matched) + 1.5))
  }
}

writeLines(capture.output(utils::sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
writeLines(c(
  paste("Analysis date:", Sys.Date()),
  paste("clusterProfiler:", as.character(utils::packageVersion("clusterProfiler"))),
  paste("org.Hs.eg.db:", as.character(utils::packageVersion("org.Hs.eg.db"))),
  paste("Background Entrez IDs:", length(background_entrez)),
  "KEGG organism: hsa",
  "Upregulated input genes: adjusted p < 0.05 and log2FoldChange > 0.5",
  "Significant pathways: Benjamini-Hochberg adjusted p < 0.05"
), file.path(out_dir, "run_metadata.txt"))
message("KEGG enrichment completed. Results are in results/KEGG/.")
