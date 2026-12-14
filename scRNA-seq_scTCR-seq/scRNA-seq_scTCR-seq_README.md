# 10x Genomics scRNA-seq and scTCR-seq

## Overview

This directory documents the single-cell RNA sequencing (scRNA-seq) and single-cell T cell receptor sequencing (scTCR-seq) workflow used in this study. Library preparation and sequencing were performed by LC-Bio Technology (Hangzhou, China). Primary data processing and downstream analyses were conducted using the LC-Bio cloud-based analysis platform and the software workflows described below.

## Library preparation and sequencing

Cells were processed using the 10x Genomics Chromium system according to the manufacturer's guidelines. For scRNA-seq, libraries were generated using the Chromium Next GEM Single Cell 5′ Kit v2. TCR sequencing libraries were constructed using the Chromium Single Cell Human TCR Amplification Kit.

The cDNA libraries and final sequencing products were quality-controlled using the Bioanalyzer High Sensitivity DNA Kit. Libraries were normalized to 4 nM, pooled, and sequenced by LC-Bio Technology (Hangzhou, China) on an Illumina NovaSeq 6000 system using paired-end 150-bp reads.

## scRNA-seq data processing and analysis

Raw sequencing data were demultiplexed and converted to FASTQ files using Illumina bcl2fastq (v5.0.1). FASTQ files were processed using Cell Ranger (v9.0.1) for read alignment to the Ensembl human reference genome (GRCh38), UMI counting, and gene expression quantification.

Cells with fewer than 500 detected genes or more than 25% mitochondrial gene content were excluded. Doublets were identified and removed using DoubletFinder (v2.0.4). Subsequent analyses were performed using Seurat (v4.4.0). Data were normalized with `NormalizeData`, highly variable genes were identified with `FindVariableFeatures`, and expression values were scaled with `ScaleData`. Principal component analysis was performed using `RunPCA`; cell neighborhoods and clusters were determined using `FindNeighbors` and `FindClusters`. Cluster visualization was performed using `DimPlot`.

Cluster marker genes were identified using `FindAllMarkers`. Gene set enrichment analysis was performed using clusterProfiler (v4.12.6) with default parameters and gene annotations from org.Hs.eg.db (v3.19). For module scoring with Seurat's `AddModuleScore`, gene sets were obtained from the Gene Ontology (GO) collections in MSigDB (2024 release).

## Single-cell TCR-seq analysis

Paired TCR V(D)J sequences were assembled and annotated using the `cellranger vdj` pipeline in Cell Ranger (v9.0.1; 10x Genomics). Clonotypes were defined as groups of cells sharing identical productive CDR3 nucleotide sequences for both TCRα and TCRβ chains.

## Data availability

Raw sequencing data have been deposited in the Genome Sequence Archive (GSA), National Genomics Data Center.

**GSA accession:** [HRA016427]

## Analysis provenance and scope

Sequencing was performed by LC-Bio Technology, and data processing and analyses were conducted using the LC-Bio cloud-based analysis platform together with the software and versions listed above. This README records the experimental and computational workflow described in the manuscript. It does not claim to reproduce the internal implementation of the vendor's cloud platform.

Any study-specific analysis scripts, exported analysis tables, sample annotations, and additional parameters used for manuscript figures should be provided separately when applicable. No raw sequencing files are redistributed in this directory.
