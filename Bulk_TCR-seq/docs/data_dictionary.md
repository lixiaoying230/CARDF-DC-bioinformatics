# Vendor-generated clonotype table: data dictionary

The following fields are present in the vendor-generated clonotype table example supplied for this study. Retain the original column headers when working with the vendor exports.

| Field | Description |
|---|---|
| `Clone.ID` | Vendor-assigned clonotype identifier. |
| `Clone.Count` | Vendor-reported count/abundance for the clonotype. The precise counting unit follows the vendor's output definition. |
| `Clone.Fraction` | Relative frequency of the clonotype within the sample, as provided by the vendor. Values in the supplied example are fractions (e.g., 0.023), not percentages. |
| `V.Segment` | Annotated TCRβ V gene segment. |
| `D.Segment` | Annotated TCRβ D gene segment. |
| `J.Segment` | Annotated TCRβ J gene segment. |
| `C.Segment` | Annotated TCRβ constant-region segment. |
| `CDR3.Gene.Sequence` | CDR3 nucleotide sequence. |
| `CDR3.AA.Sequence` | CDR3 amino acid sequence; this was the sequence field used for the study-specific clonotype presence/overlap comparisons. |

## Fields used in the manuscript analyses

- `CDR3.AA.Sequence`: sequence-level matching, newly appearing clonotype identification, longitudinal tracking, and Venn diagram overlap.
- `Clone.Count`: thresholds of ≥3 or ≥10, depending on the analysis definition.
- `Clone.Fraction`: summation across the persistent newly expanding clonotype set to calculate accumulated frequency.

## Notes

1. The study's amino-acid-level comparisons use `CDR3.AA.Sequence`, not `CDR3.Gene.Sequence`.
2. Missing clonotypes in a sample were treated as not detected for the set comparisons described in `analysis_methods.md`.
3. Before aggregating any repeated `CDR3.AA.Sequence` values, inspect the original vendor table and confirm the appropriate handling. Do not silently sum or discard repeated rows.
