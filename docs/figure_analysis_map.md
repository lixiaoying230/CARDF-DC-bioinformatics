# Manuscript figure analysis map

| Manuscript panel | Comparison / input | Reproduction script |
|---|---|---|
| Four-group selected-gene heatmap | 25 selected genes across MK, DEC, FC, and DF | `scripts/02_generate_heatmaps.R` |
| CARDF-DC vs CARD-DC KEGG | `DFvsDEC`; adjusted p < 0.05 and log2FC > 1 gene input filter | `scripts/03_kegg_enrichment.R` |
| CARDF-DC vs CARF-DC KEGG | `DFvsFC`; adjusted p < 0.05 and log2FC > 1 gene input filter | `scripts/03_kegg_enrichment.R` |
| CARD-DC vs Mock-DC DEG heatmap | `DECvsMK`; adjusted p < 0.05 and |log2FC| > 1 | `scripts/02_generate_heatmaps.R` |
| CARF-DC vs Mock-DC DEG heatmap | `FCvsMK`; adjusted p < 0.05 and |log2FC| > 1 | `scripts/02_generate_heatmaps.R` |
| CARD-DC vs Mock-DC KEGG | `DECvsMK`; raw p < 0.05 and log2FC > 1 gene input filter | `scripts/03_kegg_enrichment.R` |
| CARF-DC vs Mock-DC KEGG | `FCvsMK`; raw p < 0.05 and log2FC > 1 gene input filter | `scripts/03_kegg_enrichment.R` |
