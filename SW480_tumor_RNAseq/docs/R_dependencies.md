# R dependencies

The workflow was written for R and uses the following packages:

- `DESeq2`: differential-expression analysis from raw gene counts.
- `pheatmap`: heatmap generation.
- `clusterProfiler`: KEGG over-representation analysis.
- `org.Hs.eg.db`: human gene-symbol to Entrez Gene ID annotation.
- `AnnotationDbi`: annotation infrastructure used by Bioconductor packages.
- `ggplot2`: KEGG dot plots.

Install with:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("DESeq2", "clusterProfiler", "org.Hs.eg.db", "AnnotationDbi"))
install.packages(c("pheatmap", "ggplot2"))
```

The scripts record `sessionInfo()` and relevant package versions in their output directories after execution.
