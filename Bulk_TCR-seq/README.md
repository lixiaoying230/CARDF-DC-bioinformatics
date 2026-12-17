# Bulk TCR-seq

## Overview

Bulk T cell receptor (TCR) β-chain repertoire sequencing was performed by ImmuQuad Biotech (Hangzhou, China). Samples included peripheral blood, tumor tissue, and CD3+ T cells obtained after in vitro co-culture.

## Sequencing

Total RNA was isolated using TRIzol reagent. TCRβ repertoire libraries were prepared using the ImmuHub® TCR α/β High-Throughput Sequencing Kit (with UMIs; ImmuQuad Biotech; Cat# 1009601), based on a 5′ RACE-based unbiased amplification strategy targeting TCRβ constant regions.

Sequencing was performed on an Illumina NovaSeq® platform in paired-end 150-bp mode.

## Primary processing

Raw sequencing data were processed by ImmuQuad using the ImmuHub UMI5RACE algorithm (version 1.24.0). UMIs were used for error correction and duplicate removal. TCR V, D, J, and C segments were aligned to NCBI reference sequences, followed by CDR3 extraction and clonotype assembly. Non-productive rearrangements were excluded.

The vendor-generated clonotype tables include clonotype counts and fractions, V/D/J/C segment annotations, and CDR3 nucleotide and amino acid sequences.

## Downstream analyses

Study-specific downstream analyses were performed using the vendor-generated clonotype tables. The analysis methods, sample comparisons, and operational definitions used in the manuscript are described in [`docs/analysis_methods.md`](docs/analysis_methods.md).

The sample information is provided in [`metadata/sample_metadata.csv`](metadata/sample_metadata.csv), with the analysis-to-sample mapping in [`metadata/analysis_sample_map.csv`](metadata/analysis_sample_map.csv).

## Data availability

Raw sequencing data have been deposited in the Genome Sequence Archive (GSA-Human), National Genomics Data Center.

GSA-Human accession:**HRA016613**

## Software

ImmuHub UMI5RACE algorithm (version 1.24.0). Vendor-provided software resource:

https://github.com/Immuquad-bioinfo/ImmuHub_Analyzer
