# R dependencies

- Base R (data preparation and gene-list extraction).
- `pheatmap` (heatmap generation).
- `clusterProfiler` 4.8.1 (KEGG over-representation analysis).
- `org.Hs.eg.db` and `AnnotationDbi` (human gene-symbol-to-Entrez mapping).
- `ggplot2` (KEGG dot plots).

The KEGG script writes `sessionInfo.txt` and `run_metadata.txt` to `results/KEGG/`; the heatmap script writes `sessionInfo.txt` to `results/heatmaps/`.
