# Bulk RNA-seq sequencing and upstream analysis

Sequencing and upstream analysis were performed by **Novogene**, as recorded in the 21-sample project report. The following information describes the vendor-reported analysis underlying the processed FPKM inputs supplied with the figure-reproduction scripts.

| Step | Method / software | Version or reported criterion |
| --- | --- | --- |
| Sequencing | Illumina NovaSeq, paired-end reads | 150 bp (PE150) |
| Read quality filtering | fastp | Adapter-containing, poly-N, and low-quality reads removed |
| Alignment | HISAT2 | 2.0.5; vendor default settings |
| Gene-level quantification | featureCounts | 1.5.0-p3; vendor default settings |
| Differential expression | DESeq2 | 1.20.0; Benjamini–Hochberg adjustment; adjusted p ≤ 0.05 and absolute log2 fold change ≥ 1 in the project report |
| GO / KEGG enrichment | clusterProfiler | 3.8.1; adjusted p < 0.05 |

**Reference assembly:** Human GRCh38 (as specified in the study Methods).

**Project comparisons:** Dec vs UT; Fc vs UT; DF vs UT; LPS vs UT; CAR vs MK, with three experimental rounds per condition from one donor.

The repository reproduces the manuscript's downstream 16-gene activation-score plot and four-gene-set heatmap from processed FPKM measurements. It does not reproduce the vendor's upstream FASTQ-to-count pipeline or other optional analyses in the provider report.
