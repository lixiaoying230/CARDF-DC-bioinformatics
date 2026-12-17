# Single-cell RNA-seq and TCR-seq analyses

## Overview

This document summarizes the single-cell RNA sequencing (scRNA-seq), single-cell T cell receptor sequencing (scTCR-seq), and integrated analyses performed for three patients (A1-1, A1-2, and A1-3). Paired pretreatment (D0) and post-treatment (1M) samples were analyzed.

Library preparation, sequencing, and the cloud-based data analyses described below were performed by LC-Bio Technology (Hangzhou, China). The analyses and visualizations summarized here were generated using the LC-Bio cloud-based analysis platform.

## Sequencing and data processing

Cells were processed using the 10x Genomics Chromium system. scRNA-seq libraries were prepared using the Chromium Next GEM Single Cell 5′ Kit v2, and TCR libraries were prepared using the Chromium Single Cell Human TCR Amplification Kit. Library quality was assessed using the Bioanalyzer High Sensitivity DNA Kit. Libraries were normalized to 4 nM, pooled, and sequenced by LC-Bio Technology on an Illumina NovaSeq 6000 system using paired-end 150-bp reads.

Raw sequencing data were demultiplexed and converted to FASTQ files using Illumina bcl2fastq (v5.0.1). scRNA-seq FASTQ files were processed using Cell Ranger (v9.0.1) for alignment to the Ensembl human reference genome (GRCh38), UMI counting, and gene expression quantification. Cells with fewer than 500 detected genes or more than 25% mitochondrial gene content were excluded. Doublets were identified and removed using DoubletFinder (v2.0.4).

Subsequent scRNA-seq analyses were performed using Seurat (v4.4.0). Data were normalized using `NormalizeData`, variable genes were identified using `FindVariableFeatures`, and expression values were scaled using `ScaleData`. Principal component analysis was performed using `RunPCA`, and cell neighborhoods and clusters were determined using `FindNeighbors` and `FindClusters`. Cluster visualization was performed using `DimPlot`. Marker genes were identified using `FindAllMarkers`. Gene set enrichment analysis was performed using clusterProfiler (v4.12.6), with gene annotations from org.Hs.eg.db (v3.19). Gene sets used for Seurat `AddModuleScore` were obtained from the Gene Ontology (GO) collections in MSigDB (2024 release).

Paired TCR V(D)J sequences were assembled and annotated using the `cellranger vdj` pipeline in Cell Ranger (v9.0.1). Paired TCR clonotypes were defined based on identical productive CDR3 nucleotide sequences in both the TCRα and TCRβ chains.

## Patient-specific scRNA-seq analyses

### Patient A1-1

#### Cell annotation and cell proportion analysis

Cells were annotated into 17 populations using canonical cell-type marker genes:

1. CD4 Naive/Tcm
2. CD4 Tem/Teff
3. CD8 Naive/Tcm
4. CD8 Tem
5. CD8 T effector
6. Treg
7. γδT
8. NK
9. NKT
10. Naive B cell
11. Activated B cell
12. Plasmablast
13. Plasma
14. Neu
15. cDC
16. Mono/Mac
17. Platelet

UMAP plots were displayed separately for D0 and 1M. The proportions of the annotated cell populations were compared between the two time points and displayed as bar plots.

#### Expression of immune effector-associated genes in T-cell subsets

Expression of IFNG, TNF, CCL4, and CCL5 was examined separately in the following T-cell subsets:

- CD4 Teff
- CD8 Tem
- CD8 Teff

Expression was compared between D0 (baseline) and 1M (post-treatment) and visualized using violin plots.

#### CellChat analysis of cell–cell communication

CellChat analysis was performed to compare cell–cell communication between D0 and 1M.

**Sender populations:** Mono/Mac and cDC.

**Receiver populations:**

- CD8 Naive/Tcm
- CD8 T effector
- CD4 Naive/Tcm
- CD4 Tem/Teff
- CD8 Tem
- NKT

The displayed ligand–receptor interactions were:

- ICAM2 – ITGAL + ITGB2
- ICAM1 – ITGAL + ITGB2
- CD86 – CD28
- HLA-DQB1 – CD4
- HLA-DQA1 – CD4
- HLA-DPB1 – CD4
- HLA-DPA1 – CD4
- HLA-DRB5 – CD4
- HLA-DRB1 – CD4
- HLA-DRA – CD4
- HLA-C – CD8B
- HLA-B – CD8B
- HLA-A – CD8B
- HLA-C – CD8A
- HLA-B – CD8A
- HLA-A – CD8A

The plots display communication probability and the indicated statistical significance category (p < 0.01).

#### scTCR-seq clonotype distribution

Cells with paired TCRα and TCRβ information were included. Clonotypes were analyzed across all available samples from patient A1-1, without restriction to a specific cell subset. D0 and 1M samples were analyzed separately.

Clonotypes were classified according to the number of cells assigned to each clonotype:

| Category  | Clone size        |
| --------- | -----------------:|
| Clone = 1 | 1 cell            |
| Clone = 2 | 2 cells           |
| Clone > 2 | More than 2 cells |

Donut charts show the proportion of paired TCR clonotypes in each clone-size category for D0 and 1M.

### Patient A1-2

#### Cell annotation and cell proportion analysis

Cells were annotated into 13 populations using canonical cell-type marker genes:

1. CD4 Naive/Tcm
2. CD4 Tem/Teff
3. CD8 Naive/Tcm
4. CD8 cytotoxicity
5. Treg
6. γδT
7. NK
8. B cell
9. Plasma
10. cDC
11. Mono/Mac
12. Mast cell
13. Platelet

UMAP plots and cell population proportions were evaluated for D0 and 1M. For the cell proportion analysis, the denominator was the total number of cells across the 13 annotated populations in each sample.

#### Cytotoxicity-associated gene expression in lymphocyte subsets

The expression of the following 10 genes was examined separately in six lymphocyte subsets:

**Genes:** GZMA, GZMB, GZMH, GZMK, GZMM, GNLY, NKG7, CST7, PRF1, and CCL4.

**Cell subsets:**

- CD4 Naive/Tcm
- CD4 Tem/Teff
- CD8 Naive/Tcm
- CD8 cytotoxicity
- NK
- γδT

Expression of each gene was compared between D0 and 1M.

#### APC-associated gene expression

The expression of 10 APC-associated genes was examined in cDC, Mono/Mac, and B-cell populations:

**Genes:** CD86, CD83, MS4A7, HLA-B, HLA-DRA, HLA-DRB5, HLA-DQA1, HLA-DQB1, HLA-DPA1, and HLA-DPB1.

Expression was evaluated separately for each gene and compared between D0 and 1M.

#### GO immune-related gene set scoring

GO-related immune gene set scores were evaluated across the overall PBMC population, without stratification by cell subset. Scores were calculated using Seurat `AddModuleScore` with gene sets from the GO collections in MSigDB (2024 release).

The displayed gene sets were:

1. Activation of immune response
2. Activation of innate immune response
3. Lymphocyte activation
4. T cell activation
5. B cell activation
6. Natural killer cell activation
7. Gamma delta T cell activation
8. Monocyte activation
9. Macrophage activation
10. Dendritic cell migration

Scores were compared between D0 and 1M.

#### KEGG pathway enrichment in selected cell subsets

For patient A1-2, KEGG pathway enrichment analysis was performed separately in six cell subsets using the LC-Bio cloud-based analysis platform. The displayed pathways were those reported as upregulated in the 1M-versus-D0 comparison.

**CD8 cytotoxicity**

- NF-kappa B signaling pathway
- Cytokine-cytokine receptor interaction
- T cell receptor signaling pathway
- cGMP-PKG signaling pathway
- Chemokine signaling pathway
- TNF signaling pathway
- PI3K-Akt signaling pathway
- Glycolysis / Gluconeogenesis
- Oxidative phosphorylation

**CD4 Tem/Teff**

- IL-17 signaling pathway
- T cell receptor signaling pathway
- Th17 cell differentiation
- Cytokine-cytokine receptor interaction
- cAMP signaling pathway
- Chemokine signaling pathway
- PI3K-Akt signaling pathway
- Oxidative phosphorylation

**NK**

- Oxidative phosphorylation
- Natural killer cell mediated cytotoxicity
- TNF signaling pathway
- Cytokine-cytokine receptor interaction
- PI3K-Akt signaling pathway
- MAPK signaling pathway
- Glycolysis / Gluconeogenesis
- NF-kappa B signaling pathway
- JAK-STAT signaling pathway

**B cell**

- B cell receptor signaling pathway
- Cytokine-cytokine receptor interaction
- Glycolysis / Gluconeogenesis
- cAMP signaling pathway
- PI3K-Akt signaling pathway
- cGMP-PKG signaling pathway
- Protein processing in endoplasmic reticulum
- Cell adhesion molecules
- Antigen processing and presentation
- Oxidative phosphorylation

**Mono/Mac**

- AMPK signaling pathway
- TNF signaling pathway
- Fc epsilon RI signaling pathway
- PI3K-Akt signaling pathway
- C-type lectin receptor signaling pathway
- Cytokine-cytokine receptor interaction
- NF-kappa B signaling pathway
- cGMP-PKG signaling pathway
- Glycolysis / Gluconeogenesis
- NOD-like receptor signaling pathway
- Toll-like receptor signaling pathway
- Fc gamma R-mediated phagocytosis
- MAPK signaling pathway
- Endocytosis
- Chemokine signaling pathway
- Antigen processing and presentation
- Cell adhesion molecules
- Lysosome
- Oxidative phosphorylation
- Phagosome

**cDC**

- C-type lectin receptor signaling pathway
- NF-kappa B signaling pathway
- Toll-like receptor signaling pathway
- AMPK signaling pathway
- TNF signaling pathway
- Cytokine-cytokine receptor interaction
- Proteasome
- Fc gamma R-mediated phagocytosis
- Fc epsilon RI signaling pathway
- PI3K-Akt signaling pathway
- MAPK signaling pathway
- NOD-like receptor signaling pathway
- Endocytosis
- Lysosome
- Protein processing in endoplasmic reticulum
- Cell adhesion molecules
- Antigen processing and presentation
- Glycolysis / Gluconeogenesis
- Oxidative phosphorylation
- Phagosome

#### CellChat analysis of cell–cell communication

CellChat analysis compared D0 and 1M samples.

**Analysis 1: Mono/Mac and cDC as sender populations**

Sender populations: Mono/Mac and cDC.

Receiver populations:

- CD4 Naive/Tcm
- CD4 Tem/Teff
- CD8 Naive/Tcm
- CD8 cytotoxicity
- NK
- γδT

Displayed ligand–receptor interactions:

- TGFB1 – TGFBR1 + TGFBR2
- TNF – TNFRSF1B
- ICAM2 – ITGAL + ITGB2
- ICAM1 – ITGAL + ITGB2
- CD86 – CD28
- HLA-DQB1 – CD4
- HLA-DQA2 – CD4
- HLA-DQA1 – CD4
- HLA-DPB1 – CD4
- HLA-DPA1 – CD4
- HLA-DRB5 – CD4
- HLA-DRB1 – CD4
- HLA-DRA – CD4
- HLA-C – CD8B
- HLA-B – CD8B
- HLA-A – CD8B
- HLA-C – CD8A
- HLA-B – CD8A
- HLA-A – CD8A
- CD48 – CD244A

**Analysis 2: B cells and plasma cells as sender populations**

Sender populations: B cell and Plasma cell.

Receiver populations:

- CD4 Naive/Tcm
- CD4 Tem/Teff
- CD8 Naive/Tcm
- CD8 cytotoxicity
- NK
- γδT

Displayed ligand–receptor interactions:

- TGFB1 – TGFBR1 + TGFBR2
- ICAM2 – ITGAL + ITGB2
- ICAM1 – ITGAL + ITGB2
- CD86 – CD28
- HLA-DQB1 – CD4
- HLA-DQA2 – CD4
- HLA-DQA1 – CD4
- HLA-DPB1 – CD4
- HLA-DPA1 – CD4
- HLA-DRB5 – CD4
- HLA-DRB1 – CD4
- HLA-DRA – CD4
- HLA-C – CD8B
- HLA-B – CD8B
- HLA-A – CD8B
- HLA-C – CD8A
- HLA-B – CD8A
- HLA-A – CD8A
- CD48 – CD244A

The plots display communication probability and the indicated p-value categories (p < 0.01 and 0.01 < p < 0.05).

#### scTCR-seq analysis in the CD8 cytotoxicity subset

Only cells with paired TCRα and TCRβ information were included.

**Top 20 clonotypes**

The 20 most abundant clonotypes in the CD8 cytotoxicity subset were selected based on the number of cells assigned to each clonotype. The number of cells per clonotype was displayed as a bar plot. This analysis included the patient's available samples collectively and was not separated into D0 and 1M.

**Clonotype size distribution**

For the CD8 cytotoxicity subset, clonotypes were classified according to the number of cells assigned to each clonotype (clone size, X):

| Category      | Clone size  |
| ------------- | -----------:|
| Single        | 0 < X ≤ 1   |
| Small         | 1 < X ≤ 5   |
| Medium        | 5 < X ≤ 20  |
| Large         | 20 < X ≤ 50 |
| Hyperexpanded | X > 50      |

For each time point (D0 and 1M), the absolute number of cells belonging to clonotypes in each size category was calculated and displayed.

#### Mapping expanded clonotypes onto the scRNA-seq UMAP

Large and hyperexpanded clonotypes identified in the CD8 cytotoxicity subset were mapped onto the global scRNA-seq UMAP using the barcode correspondence between scTCR-seq and scRNA-seq data.

The highlighted clonotypes were TCR3, TCR5, TCR9, TCR10, TCR12, TCR15, and TCR16. Cells outside the highlighted clonotypes were labeled as NA in the displayed classification.

#### Cytotoxicity-associated gene expression in expanded clonotype-associated cells

The expression of 11 genes was examined in cells associated with the selected large and hyperexpanded clonotypes:

- GZMA
- GZMB
- GZMH
- GZMK
- GZMM
- GNLY
- NKG7
- CST7
- PRF1
- CCL4
- CCL5

Gene expression distributions were visualized using ridge plots.

#### Candidate TCR clonotypes selected for downstream reconstruction

Ten clonotypes from the CD8 cytotoxicity subset of patient A1-2 were selected for downstream TCR reconstruction:

- **Detected after treatment:** TCR3, TCR5, TCR9, TCR10, and TCR12.
- **Detected exclusively in pretreatment samples:** TCR11, TCR13, TCR21, TCR22, and TCR32.

The corresponding TCRα and TCRβ variable-region amino acid sequences were identified. These candidates were subsequently used for TCR expression cassette design, lentiviral vector construction, and generation of TCR-T cells from healthy-donor T cells, as described in the manuscript Methods.

### Patient A1-3

#### Cell annotation and cell proportion analysis

Cells were annotated into 18 populations using canonical cell-type marker genes:

1. CD4 Naive/Tcm
2. CD4 Tem/Teff
3. CD8 Naive/Tcm
4. CD8 Tem
5. CD8 Teff
6. γδT
7. NKT
8. NK
9. Naive B cell
10. Activated B cell
11. Plasma
12. cDC
13. GZMB+ Mac
14. Mono/Mac
15. Neu
16. Mast cell
17. Platelet
18. Unknown

UMAP plots were displayed separately for D0 and 1M. The proportions of the annotated cell populations were compared between the two time points and displayed as bar plots.

#### Cytotoxicity-associated gene expression in T-cell and NK-cell subsets

The expression of six genes was examined separately in four cell subsets:

**Genes:** GZMA, GNLY, NKG7, CST7, PRF1, and CCL5.

**Cell subsets:**

- CD8 Tem
- CD8 Teff
- NK
- NKT

Expression was compared between D0 (baseline) and 1M (post-treatment) and visualized using violin plots.

#### CellChat analysis of cell–cell communication

CellChat analysis compared D0 and 1M samples.

**Sender populations:** Mono/Mac and cDC.

**Receiver populations:**

- CD4 Tem/Teff
- NK
- CD8 T effector
- CD8 Tem
- CD8 Naive/Tcm
- CD4 Naive/Tcm
- NKT

Displayed ligand–receptor interactions:

- ICAM1 – ITGAL + ITGB2
- CD86 – CD28
- HLA-DQB1 – CD4
- HLA-DQA1 – CD4
- HLA-DPB1 – CD4
- HLA-DPA1 – CD4
- HLA-DRB5 – CD4
- HLA-DRB1 – CD4
- HLA-DRA – CD4
- HLA-C – CD8B
- HLA-B – CD8B
- HLA-A – CD8B
- HLA-C – CD8A
- HLA-B – CD8A
- HLA-A – CD8A
- CLEC2B – KLRB1
- CLEC2D – KLRB1
- CD48 – CD244A

The plots display communication probability and the indicated statistical significance category (p < 0.01).

#### scTCR-seq clonotype distribution

Cells with paired TCRα and TCRβ information were included. Clonotypes were analyzed across all eligible cells rather than within a specific cell subset. D0 and 1M samples were analyzed separately.

Clonotypes were classified according to the number of cells assigned to each clonotype:

| Category  | Clone size        |
| --------- | -----------------:|
| Clone = 1 | 1 cell            |
| Clone = 2 | 2 cells           |
| Clone > 2 | More than 2 cells |

Donut charts show the proportion of paired TCR clonotypes in each clone-size category for D0 and 1M.

## Data availability and sample identification

Raw sequencing data for the three patients have been deposited in the Genome Sequence Archive for Human (GSA-Human).

**GSA-Human accession:** **`[HRA016427]`**

The sample identifiers used in the deposited data correspond to the patients in this study as follows:

| GSA-Human sample prefix | Patient | Samples represented |
| ----------------------- | ------- | ------------------- |
| WQR                     | A1-1    | D0 and 1M           |
| LY                      | A1-2    | D0 and 1M           |
| CWW                     | A1-3    | D0 and 1M           |

## Analysis platform

The scRNA-seq, scTCR-seq, and integrated single-cell analyses described in this document were performed using the LC-Bio cloud-based analysis platform. Sequencing and cloud-based analysis services were provided by LC-Bio Technology (Hangzhou, China).
