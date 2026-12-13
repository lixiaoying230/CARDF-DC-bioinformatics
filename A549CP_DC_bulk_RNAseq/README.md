# A549CP co-culture DC bulk RNA-seq analysis

## Overview

This repository contains the provider-exported expression and differential-expression data, together with R scripts for the downstream analyses shown in the manuscript. DCs were recovered after co-culture with A549CP tumor cells. The experiment included four DC groups with three biological replicates per group (12 samples total).

| Sample code | DC group | Samples   |
| ----------- | -------- | --------- |
| MK          | Mock-DC  | MK1–MK3   |
| DEC         | CARD-DC  | DEC1–DEC3 |
| FC          | CARF-DC  | FC1–FC3   |
| DF          | CARDF-DC | DF1–DF3   |

## Data availability

Raw sequencing data have been deposited in the Genome Sequence Archive for Human (GSA-Human) under accession [HRA016708].

## Data files

- `data/source/novogene_combined_expression_DEG_table_original.csv`: unchanged combined expression and differential-expression export supplied by Novogene.
- `data/expression/gene_counts.csv`: gene-level count matrix for all 12 samples.
- `data/expression/FPKM_matrix.csv`: FPKM matrix for all 12 samples.
- `data/annotation/gene_annotation.csv`: gene annotation supplied with the provider export.
- `data/differential_expression/`: provider-exported statistics for five pairwise comparisons.
- `data/gene_lists/`: gene lists generated using the manuscript's stated filters, including the 25 genes displayed in the four-group heatmap.
- `data/figure_reference/KEGG_pathways_reported_in_manuscript.csv`: KEGG pathway names transcribed from the manuscript figure panels.
- `metadata/`: sample information and comparison definitions.

## Analysis provenance

Raw-read quality control, alignment, and gene-level quantification were performed by Novogene. Provider-supplied count and FPKM matrices and pairwise differential-expression statistics were exported from NovoMagic, Novogene's online analysis platform (https://magic-plus.novogene.com). The provider's biological-replicate differential-expression analysis was recorded as DESeq2 version 1.42.0. The provider-exported differential-expression results are included in this repository; the scripts below do not refit the DESeq2 model or reproduce proprietary NovoMagic internals.

The repository scripts provide a transparent, reproducible implementation of downstream gene filtering, heatmap generation, and KEGG over-representation analysis based on the supplied provider exports. KEGG enrichment is implemented in R with clusterProfiler version 4.8.1 and human gene-symbol-to-Entrez mapping through org.Hs.eg.db. Because the provider platform does not expose its internal identifier-mapping implementation or the exact KEGG database snapshot, pathway statistics may differ slightly from the original NovoMagic output if those resources differed.

## Manuscript comparisons and filters

The comparison code denotes numerator versus denominator.

| Comparison | Biological comparison | Analysis and gene-level filter                     |
| ---------- | --------------------- | -------------------------------------------------- |
| `DFvsDEC`  | CARDF-DC vs CARD-DC   | KEGG input genes: adjusted p < 0.05 and log2FC > 1 |
| `DFvsFC`   | CARDF-DC vs CARF-DC   | KEGG input genes: adjusted p < 0.05 and log2FC > 1 |
| `DECvsMK`  | CARD-DC vs Mock-DC    | Heatmap DEGs: adjusted p < 0.05 and                |
| `FCvsMK`   | CARF-DC vs Mock-DC    | Heatmap DEGs: adjusted p < 0.05 and                |

For KEGG pathway-level significance, adjusted p < 0.05 is used. The pathway names displayed in the manuscript panels are listed in `data/figure_reference/KEGG_pathways_reported_in_manuscript.csv`.

## Reproducing the analyses

Install the required R packages before running the scripts:

```r
install.packages(c("pheatmap", "ggplot2", "BiocManager"))
BiocManager::install(c("clusterProfiler", "org.Hs.eg.db", "AnnotationDbi"))
```

Run the following scripts from the repository root, in order.

### 1. Prepare data and gene lists

```r
source("scripts/01_prepare_and_extract.R")
```

This script reads the original Novogene export and recreates the count matrix, FPKM matrix, annotation table, provider-exported differential-expression tables, sample metadata, comparison manifest, and all manuscript-specific gene lists. It also writes the 25-gene list used for the four-group heatmap.

### 2. Generate heatmaps

```r
source("scripts/02_generate_heatmaps.R")
```

Required package: `pheatmap`.

The script generates the four-group selected-gene heatmap and the CARD-DC vs Mock-DC and CARF-DC vs Mock-DC differential-gene heatmaps. FPKM values are transformed as log2(FPKM + 1) and standardized by gene (row-wise Z scores). Samples are displayed in the fixed order MK1–MK3, DEC1–DEC3, FC1–FC3, and DF1–DF3. PDF files and the R session information are written to `results/heatmaps/`.

### 3. Perform KEGG enrichment

```r
source("scripts/03_kegg_enrichment.R")
```

Required packages: `clusterProfiler`, `org.Hs.eg.db`, `AnnotationDbi`, and `ggplot2`.

The script maps gene symbols to Entrez Gene IDs, uses genes detected with non-zero counts in at least one sample as the background universe, performs human KEGG over-representation analysis, and exports all pathways and pathways with adjusted p < 0.05. It also exports the pathways matching the terms shown in the manuscript panels and generates corresponding dot plots. Results and session information are written to `results/KEGG/`.

## Software

- NovoMagic provider analysis: DESeq2 1.42.0 for differential-expression analysis with biological replicates.
- R downstream KEGG analysis: clusterProfiler 4.8.1.
- R heatmap generation: pheatmap.
- Human gene annotation for KEGG mapping: org.Hs.eg.db.

The KEGG database is accessed online; pathway annotations may be updated over time. The script records the package versions and run date in the output directory. The scripts and parameters in this repository document the downstream analyses performed on the provider-supplied data and do not contain proprietary NovoMagic source code.
