# CARDF-DC bulk RNA-seq figure reproducibility

This repository provides processed expression inputs and executable Python scripts for reproducing the two downstream RNA-seq analyses presented in the CARDF-DC study: (1) a 16-gene DC activation-associated score and (2) a four-gene-set expression-change heatmap.

Sequencing and upstream RNA-seq processing were performed by Novogene. The scripts provided here independently reproduce the **downstream figure calculations** from the provider-derived FPKM expression estimates; they are not the original Novogene FASTQ-processing workflow.

## Contents

- `metadata/sample_metadata.csv`: samples, treatments, and experimental rounds (21 samples, 7 groups, 3 rounds).
- `metadata/Novogene_analysis_parameters.md`: upstream analysis workflow, software versions and criteria reported by Novogene.
- `metadata/Data_Availability.md`: underlying sequencing repository.
- `DC_activation_score/`: 16-gene expression inputs, code, and expected numerical scores.
- `Functional_gene_sets/`: four-gene-set expression inputs, code, and expected heatmap values.
- `requirements.txt`: tested Python package versions.

## Run

Python 3.13 and the versions in `requirements.txt`:

```bash
python -m pip install -r requirements.txt
cd DC_activation_score
python DC_activation_signature_paired_reproduce.py
cd ../Functional_gene_sets
python panel3_4set_reproduce.py --input-csv panel3_4set_FPKM_input.csv --outdir .
```

Outputs include image files and numerical CSVs. The expected scores and heatmap matrix are included for numerical validation.

## Experimental design and analysis definitions

Seven experimental conditions: untreated DCs (UT), curdlan-stimulated DCs (Dec), immobilized-IgG-stimulated DCs (Fc), curdlan plus IgG (DF), LPS-treated DCs (LPS), Mock-DCs cocultured with tumor cells (MK), and CARDF-DCs cocultured with tumor cells (CAR). Contrasts: Dec–UT, Fc–UT, DF–UT, LPS–UT, CAR–MK.

Each condition was evaluated in three separately performed experimental rounds using cells from one donor. The treatment and control scores were paired within corresponding experimental rounds.

- **DC activation-associated score**: gene-wise Z scores of log2(FPKM + 1), calculated across 21 samples, averaged over a curated 16-gene set, then compared with the paired control.
- **Functional gene-set heatmap**: within-round differences in log2(FPKM + 1) averaged across genes in four curated sets, followed by the mean across three rounds. These descriptive scores are not GSEA/GSVA or direct measurements of receptor signaling.

## Data and provenance

See `metadata/Data_Availability.md` for the underlying sequencing data and `metadata/Novogene_analysis_parameters.md` for the vendor-reported upstream methodology. No patient-level identifiable records or internal vendor reports are distributed here.
