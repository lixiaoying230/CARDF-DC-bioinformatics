# Analysis design and parameters

## Experimental design

Bulk RNA-seq was performed on DCs recovered after co-culture with A549CP tumor cells. The dataset contains four DC groups, each with three biological replicates (12 samples total): MK, Mock-DC; DEC, CARD-DC; FC, CARF-DC; and DF, CARDF-DC.

## Provider-generated expression and differential-expression data

The sequencing provider supplied gene-level count and FPKM values and pairwise differential-expression statistics. The provider's downstream analysis was accessed through NovoMagic (Novogene; https://magic-plus.novogene.com). Differential-expression analysis for biological replicates was recorded as DESeq2 version 1.42.0. The provider-exported statistics are retained in this repository; the R scripts do not refit the DESeq2 model.

## Gene-level filters used for the manuscript analyses

| Analysis | Comparison | Filter applied to provider-exported statistics |
|---|---|---|
| Differential-gene heatmap | CARD-DC vs Mock-DC | adjusted p < 0.05 and |log2 fold change| > 1 |
| Differential-gene heatmap | CARF-DC vs Mock-DC | adjusted p < 0.05 and |log2 fold change| > 1 |
| KEGG input genes | CARDF-DC vs CARD-DC | adjusted p < 0.05 and log2 fold change > 1 |
| KEGG input genes | CARDF-DC vs CARF-DC | adjusted p < 0.05 and log2 fold change > 1 |
| KEGG input genes | CARD-DC vs Mock-DC | raw p < 0.05 and log2 fold change > 1 |
| KEGG input genes | CARF-DC vs Mock-DC | raw p < 0.05 and log2 fold change > 1 |

All fold-change filters in the scripts use strict inequalities (`> 1`).

## Heatmap processing

Heatmaps are generated from the provider-supplied FPKM matrix. Expression values are transformed as log2(FPKM + 1) and standardized by row (gene-wise Z scores). Sample order is fixed by group and biological replicate. The four-group selected-gene heatmap uses the 25 gene symbols listed in `data/gene_lists/FOUR_GROUP_HEATMAP_selected_genes.csv`.

## KEGG over-representation analysis

The R script uses clusterProfiler version 4.8.1, the human KEGG organism code `hsa`, and SYMBOL-to-Entrez Gene ID mapping through `org.Hs.eg.db`. The background universe is the set of genes with non-zero counts in at least one of the 12 samples that can be mapped to Entrez Gene IDs. The Benjamini-Hochberg method is used for multiple-testing correction; pathways with adjusted p < 0.05 are reported as significant. The KEGG database is accessed online, so results may change if the KEGG annotation is updated after the original analysis.

## Scope

This repository begins with the provider-supplied count matrix, FPKM matrix, and differential-expression exports. It documents and reproduces the downstream gene filtering, heatmap generation, and KEGG enrichment steps. Raw-read quality control, alignment, and gene-level quantification were performed by the sequencing provider and are not reimplemented here.
