# Bulk TCR-seq

## Overview

This directory documents the bulk T cell receptor (TCR) β-chain repertoire sequencing workflow used in this study. Sequencing and primary TCR repertoire processing were performed by ImmuQuad Biotech (Hangzhou, China). The downstream analyses reported in the manuscript were conducted using custom R scripts.

## Sequencing

Total RNA was isolated from peripheral blood or punctured tumor tissues using TRIzol reagent. TCRβ repertoire sequencing was performed using the ImmuHub® TCR profiling system on an Illumina NovaSeq® platform (paired-end 150-bp reads).

The library preparation used a 5′ RACE-based unbiased amplification strategy with primers targeting TCRβ constant regions. Unique molecular identifiers (UMIs) were incorporated during cDNA synthesis using the ImmuHub® TCR α/β High-Throughput Sequencing Kit (with UMIs; ImmuQuad Biotech; Cat# 1009601).

## Primary processing by ImmuQuad

Raw sequencing data were processed by ImmuQuad using the ImmuHub UMI5RACE algorithm (version 1.24.0). According to the vendor-provided workflow, UMIs were used to correct PCR and sequencing errors and remove duplicate reads. V, D, J, and C segments were aligned to NCBI reference sequences, followed by CDR3 extraction and clonotype assembly. Non-productive rearrangements were excluded. Clonotype frequency was calculated by aggregating counts of identical TCRβ CDR3 nucleotide sequences.

## Downstream analysis

Further analyses of the vendor-generated TCR repertoire data, as described in the manuscript, were performed using custom R scripts. The corresponding analysis scripts and processed input tables will be documented in this directory.

## Data availability

Raw sequencing data have been deposited in the Genome Sequence Archive (GSA), National Genomics Data Center.

**GSA accession:** [HRA016613]

## Software resource

ImmuQuad provided the following public GitHub repository as a software/code resource:

https://github.com/Immuquad-bioinfo/ImmuHub_Analyzer

The primary processing described above was performed by the vendor using the ImmuHub UMI5RACE algorithm (version 1.24.0). The link is provided as the vendor-indicated software resource; this README does not imply that every step of the vendor's production pipeline is independently implemented or reproduced by this repository.

## Scope of this directory

This directory is intended to describe the sequencing workflow, primary processing, data source, and downstream analysis framework. It does not redistribute raw sequencing files or claim to reproduce the vendor's proprietary primary-processing workflow.
