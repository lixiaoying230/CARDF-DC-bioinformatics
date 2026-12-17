# Bulk TCR-seq: downstream analysis methods

This document records the six bulk TCRβ repertoire analyses reported in the manuscript. Unless otherwise stated, clonotypes were compared using the amino acid sequence field `CDR3.AA.Sequence` from the vendor-generated clonotype tables.

## 1. Clonality Index

**Source:** Calculated and provided by ImmuQuad.

The vendor report defines the Clonality Index as:

\[
\mathrm{Clonality}=1-\frac{\mathrm{Shannon\ diversity}}{\ln(\mathrm{productive\ uniques})}
\]

where:

- **Shannon diversity** is the Shannon diversity index calculated from the productive TCR clonotype distribution.
- **Productive uniques** is the number of unique productive clonotypes in the sample.

A higher Clonality Index indicates that repertoire abundance is more concentrated in a subset of clonotypes, whereas a lower value indicates a more even distribution.

The Clonality Index values were supplied by the sequencing company. This repository documents the formula reported by the vendor and does not claim that the values were independently recalculated.

## 2. Number of Newly Expanding Clones

**Source:** Study-specific downstream comparison of vendor-generated clonotype tables.

For each patient, the D0 sample was used as the pretreatment baseline and was compared with the designated post-treatment sample used in the manuscript (D14 or 1M, depending on the patient).

A clonotype was classified as a **newly expanding clone** when both conditions were met:

1. Its `CDR3.AA.Sequence` was detected in the post-treatment sample but was not detected in the corresponding D0 sample.
2. Its `Clone.Count` in the post-treatment sample was **≥ 3**.

The **Number of Newly Expanding Clones** was the number of distinct CDR3 amino acid sequences meeting both criteria. It was not the sum of their `Clone.Count` values.

The exact patient-specific comparison pairs should be interpreted according to the sample labels and the corresponding manuscript figure.

## 3. Persistent Newly Expanding TCRβ Clones and Accumulated Frequency

**Patients analyzed:** A1-2 and A3-4.

This analysis tracked newly appearing expanded clonotypes across all available post-treatment time points for each patient. The final persistent clone set was defined by presence and the expansion threshold at every post-treatment time point.

### Patient A1-2

Time points: **D0, 1M, 3M, and 4M**.

1. Identify CDR3 amino acid sequences absent at D0 and present at 1M with `Clone.Count ≥ 3`.
2. Track these candidate clonotypes at 3M and 4M.
3. Retain only clonotypes detected at **all three** post-treatment time points (1M, 3M, and 4M), with `Clone.Count ≥ 3` at each time point.

### Patient A3-4

Time points: **D0, D14, 1M, and 7M**.

1. Identify CDR3 amino acid sequences absent at D0 and present at D14 with `Clone.Count ≥ 3`.
2. Track these candidate clonotypes at 1M and 7M.
3. Retain only clonotypes detected at **all three** post-treatment time points (D14, 1M, and 7M), with `Clone.Count ≥ 3` at each time point.

### Accumulated frequency calculation

For the final set of persistent newly expanding clonotypes, the `Clone.Fraction` values were summed at each post-treatment time point:

\[
\mathrm{Accumulated\ frequency}_t(\%) =
100 \times \sum_{i=1}^{n}\mathrm{Clone.Fraction}_{i,t}
\]

where \(n\) is the number of clonotypes in the final persistent set and \(t\) is the corresponding post-treatment time point.

The plotted y-axis was **Accumulated frequency of TCRβ (%)**. The same final persistent clone set was evaluated at each post-treatment time point.

## 4. Overlap of intratumoral TCRβ clonotypes in patient A2-2

**Samples:**

- A2-2 Tumor baseline (`23-08-00067B`)
- A2-2 Tumor post D14 (`23-08-00068B`)

The `CDR3.AA.Sequence` values from the two tumor-derived clonotype tables were compared as sets. A Venn diagram was used to display:

- clonotypes detected only in the baseline tumor sample;
- clonotypes detected only in the post-D14 tumor sample;
- clonotypes detected in both samples.

No additional `Clone.Count` threshold was specified for this overall overlap analysis.

## 5. Vendor-generated intratumoral clonotype frequency bubble plots

**Samples:** A2-2 Tumor baseline and A2-2 Tumor post D14.

The bubble plots were supplied by ImmuQuad. According to the vendor's annotation:

- each bubble represents a clonotype;
- bubble area represents the frequency of that clonotype;
- the number and density of bubbles reflect the number of clonotypes represented in the sample;
- central bubbles represent top clonotypes, with larger bubbles indicating higher-frequency dominant clonotypes.

These plots were used to visualize and compare the intratumoral TCRβ clonotype frequency distributions in the two tumor samples. They are vendor-generated visualizations and were not independently reconstructed in this repository.

## 6. TSA-associated hyperexpanded clonotypes and their overlap with tumor newly expanding clonotypes

This analysis compared TCRβ clonotypes obtained from two A2-2 PBMC-derived T-cell co-culture conditions and related the resulting clonotypes to newly expanding clonotypes identified in the A2-2 tumor.

### 6.1 In vitro T-cell co-culture and TCR sequencing

PBMCs were plated in 48-well plates (1 × 10^6 cells per well) in RPMI 1640 supplemented with 10% FBS and recombinant human IL-2 (200 U/mL). Autologous CARDF-DCs or CARDF-TSA-DCs were added at a T:DC ratio of 5:1 (2 × 10^5 DCs per well), and co-cultures were maintained at 37 °C in 5% CO2. Cultures were fed every 2 days by replacing the medium with fresh IL-2-supplemented RPMI.

After 10 days, CD3+ T cells were enriched using CD3 MicroBeads, lysed in TRIzol (Invitrogen; Cat# 15596018CN), and total RNA was extracted for downstream bulk TCR sequencing.

The two corresponding samples were:

- A2-2 D14 CARDF-TSA-DC (`23-08-00064B`)
- A2-2 D14 CARDF-DC (`26-07-00269B`)

### 6.2 TSA-associated clones

The `CDR3.AA.Sequence` values in the CARDF-TSA-DC co-culture-derived T-cell sample were compared with those in the CARDF-DC co-culture-derived T-cell sample.

A **TSA-associated clone** was defined operationally as a CDR3 amino acid sequence detected in the CARDF-TSA-DC sample but not detected in the CARDF-DC sample.

### 6.3 TSA-associated hyperexpanded clones

Among TSA-associated clones, those with `Clone.Count ≥ 100` in the CARDF-TSA-DC sample were defined as **TSA-associated hyperexpanded clones**.

### 6.4 Tumor newly expanding clones

The A2-2 tumor baseline and tumor post-D14 clonotype tables were compared using `CDR3.AA.Sequence`.

A **tumor newly expanding clone** was defined as a CDR3 amino acid sequence detected in the tumor post-D14 sample but not detected in the tumor baseline sample, with `Clone.Count ≥ 3` in the tumor post-D14 sample.

### 6.5 Overlap analysis

A Venn diagram was used to compare the CDR3 amino acid sequences in:

1. TSA-associated hyperexpanded clones; and
2. tumor newly expanding clones.

The overlap therefore represents clonotypes meeting the respective study-defined criteria in both the in vitro TSA-associated T-cell repertoire and the post-D14 tumor repertoire.

## Interpretation and implementation notes

- These clone definitions are operational, sequence-based definitions applied to the vendor-generated tables. Failure to detect a clonotype in a sample does not prove biological absence; detection may depend on sequencing depth, sample composition, and sampling.
- `CDR3.AA.Sequence` was the sequence-level identifier used for presence/absence and overlap comparisons.
- `Clone.Count` thresholds were applied only where explicitly specified: ≥3 for newly expanding and persistent clones, and ≥100 for TSA-associated hyperexpanded clones.
- The vendor-generated Clonality Index and bubble plots are identified as vendor outputs. The study-specific comparisons and definitions are identified separately.
- Before writing executable code, the original vendor exports should be checked for repeated `CDR3.AA.Sequence` entries. If repeated entries occur, the intended aggregation rule should be confirmed rather than assumed.
- The exact executable scripts and processed result tables are not included in this documentation-only package.
