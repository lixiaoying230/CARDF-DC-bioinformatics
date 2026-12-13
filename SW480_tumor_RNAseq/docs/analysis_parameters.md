# Analysis parameters

## Experimental design

Bulk RNA-seq was performed on SW480 tumor tissues collected from humanized mice four days after DC treatment. Four groups were included, with three biological replicates per group (12 samples total): Mock-DC (MK3, MK4, MK5), CARDF-DC (DF2, DF7, DF8), G12V-DC (G122, G124, G126), and CARV-DC (G12DF6, G12DF7, G12DF8).

## Input data

The selected-sample gene count and FPKM matrices were extracted from the Novogene all-gene export. Only the 12 samples listed above are retained in this repository. Raw count values are used for differential-expression analysis; FPKM values are used for heatmap visualization.

## Differential-expression analysis

DESeq2 is run with the design formula `~ group_label`. The two contrasts are CARV-DC versus CARDF-DC and CARV-DC versus G12V-DC. The numerator is CARV-DC in both contrasts, so positive log2 fold changes indicate higher expression in CARV-DC.

- Significant DEGs for the comparison heatmaps: adjusted p < 0.05 and |log2 fold change| > 0.5.
- Upregulated genes used as KEGG input: adjusted p < 0.05 and log2 fold change > 0.5.
- DESeq2 uses its standard size-factor estimation, dispersion estimation, and Wald test. The installed DESeq2 version and session information are recorded when the script is run.

## Heatmap processing

Heatmaps use the selected genes transcribed from the manuscript figure panels. FPKM values are transformed using `log2(FPKM + 1)` and standardized by gene (row-wise Z scores). Sample order follows `metadata/sample_metadata.csv`. The four-group heatmap includes 25 selected genes; the CARV-DC vs CARDF-DC and CARV-DC vs G12V-DC heatmaps include the selected gene sets shown in the corresponding manuscript panels.

## KEGG over-representation analysis

Upregulated genes are mapped from human gene symbols to Entrez Gene IDs using `org.Hs.eg.db`. The background universe consists of genes with non-zero counts in at least one of the 12 selected samples that can be mapped to Entrez IDs. KEGG enrichment uses the human organism code `hsa` and Benjamini-Hochberg correction. Pathways with adjusted p < 0.05 are considered significant. KEGG is accessed online; pathway annotations may change over time.

## Scope and reproducibility note

The scripts document the two selected-sample contrasts from the provider-supplied count matrix. They do not reproduce proprietary NovoMagic source code or internal settings. Raw-read quality control, alignment, and gene-level quantification were performed by the sequencing provider and are not reimplemented here.
