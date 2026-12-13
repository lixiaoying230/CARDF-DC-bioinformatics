# Manuscript figure analysis map

| Manuscript panel | Comparison / input | Reproduction script |
|---|---|---|
| Four-group selected-gene heatmap | 25 selected genes across Mock-DC, CARDF-DC, G12V-DC, and CARV-DC | `scripts/02_generate_heatmaps.R` |
| CARV-DC vs CARDF-DC selected-gene heatmap | Figure-derived selected gene set; DEG threshold: adjusted p < 0.05 and |log2FC| > 0.5 | `scripts/01_differential_expression.R` and `scripts/02_generate_heatmaps.R` |
| CARV-DC vs G12V-DC selected-gene heatmap | Figure-derived selected gene set; DEG threshold: adjusted p < 0.05 and |log2FC| > 0.5 | `scripts/01_differential_expression.R` and `scripts/02_generate_heatmaps.R` |
| CARV-DC vs CARDF-DC KEGG enrichment | Upregulated genes: adjusted p < 0.05 and log2FC > 0.5 | `scripts/01_differential_expression.R` and `scripts/03_kegg_enrichment.R` |
| CARV-DC vs G12V-DC KEGG enrichment | Upregulated genes: adjusted p < 0.05 and log2FC > 0.5 | `scripts/01_differential_expression.R` and `scripts/03_kegg_enrichment.R` |
