# KEGG over-representation analysis for the four manuscript comparisons.
# Run from the repository root after scripts/01_prepare_and_extract.R:
#   source("scripts/03_kegg_enrichment.R")

required_pkgs <- c("clusterProfiler", "org.Hs.eg.db", "AnnotationDbi", "ggplot2")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("Install required Bioconductor/CRAN packages: ", paste(missing_pkgs, collapse = ", "))
}
if (as.character(utils::packageVersion("clusterProfiler")) != "4.8.1") {
  warning("The provider's recorded clusterProfiler version is 4.8.1; the installed version is ",
          as.character(utils::packageVersion("clusterProfiler")),
          ". The installed version will be recorded in run_metadata.txt.")
}

annotation_file <- "data/annotation/gene_annotation.csv"
count_file <- "data/expression/gene_counts.csv"
pathway_reference_file <- "data/figure_reference/KEGG_pathways_reported_in_manuscript.csv"
if (!all(file.exists(c(annotation_file, count_file, pathway_reference_file)))) {
  stop("Run scripts/01_prepare_and_extract.R and retain the repository input files.")
}
ann <- read.csv(annotation_file, stringsAsFactors = FALSE)
counts <- read.csv(count_file, check.names = FALSE, stringsAsFactors = FALSE)
pathway_reference <- read.csv(pathway_reference_file, stringsAsFactors = FALSE)

# Use all genes detected (non-zero count in at least one sample) as the enrichment background.
count_matrix <- as.matrix(counts[, setdiff(names(counts), "gene_id"), drop = FALSE])
storage.mode(count_matrix) <- "numeric"
detected_ids <- counts$gene_id[rowSums(count_matrix, na.rm = TRUE) > 0]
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
if (length(background_entrez) < 10) stop("Too few background genes mapped to Entrez IDs.")

specs <- list(
  DFvsDEC = "upregulated_genes_DFvsDEC_for_KEGG_padj_lt0.05_LFC_gt1.csv",
  DFvsFC = "upregulated_genes_DFvsFC_for_KEGG_padj_lt0.05_LFC_gt1.csv",
  DECvsMK = "upregulated_genes_DECvsMK_for_KEGG_p_lt0.05_LFC_gt1.csv",
  FCvsMK = "upregulated_genes_FCvsMK_for_KEGG_p_lt0.05_LFC_gt1.csv"
)

out_dir <- "results/KEGG"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(background_map, file.path(out_dir, "KEGG_background_SYMBOL_to_ENTREZ.csv"), row.names = FALSE)

normalize_term <- function(x) tolower(gsub("[^a-z0-9]", "", x))

for (comparison in names(specs)) {
  input_file <- file.path("data/gene_lists", specs[[comparison]])
  gene_tab <- read.csv(input_file, stringsAsFactors = FALSE)
  input_map <- map_symbols(gene_tab$gene_name)
  write.csv(input_map, file.path(out_dir, paste0("KEGG_input_mapping_", comparison, ".csv")), row.names = FALSE)
  input_entrez <- unique(input_map$ENTREZID)
  if (length(input_entrez) < 2) stop("Fewer than two mapped input genes for ", comparison)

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
  significant <- result[!is.na(result$p.adjust) & result$p.adjust < 0.05, , drop = FALSE]
  write.csv(significant, file.path(out_dir, paste0("KEGG_", comparison, "_significant_padj_lt0.05.csv")), row.names = FALSE)

  # Select the pathway labels shown in the submitted manuscript panels.
  target_terms <- pathway_reference$pathway_name[pathway_reference$comparison_code == comparison]
  matched <- significant[normalize_term(significant$Description) %in% normalize_term(target_terms), , drop = FALSE]
  write.csv(matched, file.path(out_dir, paste0("KEGG_", comparison, "_manuscript_panel_pathways.csv")), row.names = FALSE)

  if (nrow(matched) > 0) {
    ratio_parts <- strsplit(as.character(matched$GeneRatio), "/", fixed = TRUE)
    matched$GeneRatio_numeric <- vapply(ratio_parts, function(z) as.numeric(z[1]) / as.numeric(z[2]), numeric(1))
    matched$neglog10_pvalue <- -log10(pmax(matched$pvalue, .Machine$double.xmin))
    matched$Description <- factor(matched$Description, levels = rev(matched$Description[order(matched$GeneRatio_numeric)]))
    p <- ggplot2::ggplot(matched, ggplot2::aes(x = GeneRatio_numeric, y = Description)) +
      ggplot2::geom_point(ggplot2::aes(size = Count, colour = neglog10_pvalue)) +
      ggplot2::scale_colour_gradient(low = "#4C78A8", high = "#D64B40") +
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
writeLines(c(paste("Analysis date:", Sys.Date()),
             paste("clusterProfiler:", as.character(utils::packageVersion("clusterProfiler"))),
             paste("org.Hs.eg.db:", as.character(utils::packageVersion("org.Hs.eg.db"))),
             paste("Background Entrez IDs:", length(background_entrez))),
           file.path(out_dir, "run_metadata.txt"))
message("KEGG enrichment completed. Full results, significant pathways, figure-matched pathways, and dot plots are in results/KEGG/.")
