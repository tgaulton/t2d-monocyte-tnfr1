# Transcriptional suppression of the TNF receptor and sheddase in classical monocytes of type 2 diabetes

Analysis code for a multi-study single-cell RNA sequencing reanalysis of
peripheral blood mononuclear cells (PBMCs), testing whether the TNF receptor
*TNFRSF1A* and the sheddase *ADAM17* are differentially expressed in classical
monocytes of donors with type 2 diabetes (T2D).

## Summary

Publicly available PBMC scRNA-seq from four independent studies was pooled
(45 T2D donors, 17 non-diabetic controls, 368,529 cells after quality control).
Data were corrected for ambient RNA with DecontX, integrated with Harmony by
study of origin, and clustered into 10 immune cell types. Donor-level pseudobulk
profiles of CD14 classical monocytes were modeled with Bayesian negative
binomial regression for a prespecified gene panel. Specificity, prior
sensitivity, and leave-one-out robustness were assessed.

## Source datasets

Data were obtained from the NCBI Gene Expression Omnibus. Only PBMC samples were
used; no controls were drawn from the GSE268210 cohort.

| Accession | Source | Donors used (T2D / control) |
|-----------|--------|------------------------------|
| GSE268210 | Gu et al. 2024 | 38 / 0 |
| GSE244515 | Lee et al. 2023 | 0 / 11 |
| GSE255566 | Zhao & Fang 2025 | 5 / 3 |
| GSE165816 | Theocharidis et al. 2022 (PBMC arm) | 2 / 3 |

## Pipeline

Scripts are run in order. Each reads from and writes to `results/`.

| Script | Purpose |
|--------|---------|
| `R/01_preprocessing.R` | Load, merge, QC, Harmony integration by study, clustering, monocyte identification |
| `R/02_differential_expression.R` | Donor-level pseudobulk and Bayesian negative binomial DE for the prespecified gene panel |
| `R/03_celltype_specificity.R` | Same model applied to each of the 10 cell types for *TNFRSF1A* and *ADAM17* |
| `R/04_sensitivity.R` | Prior sensitivity and leave-one-out robustness |
| `R/05_figures.R` | Figures 1, 2, and Supplementary Figure 1 |

## Model

For each gene, donor-level summed counts were modeled as

```
counts ~ offset(log(total_counts)) + group
```

with a negative binomial likelihood and a `normal(0, 1)` prior on the group
(T2D vs control) coefficient. The offset on log total library size normalizes
for differences in cell recovery and sequencing depth. Evidence is summarized by
the posterior probability of a directional effect, with a prespecified threshold
of 0.95. Coefficients are on the natural-log scale; multiply by 1.4427 for log2.

## Requirements

- R (>= 4.5)
- Seurat (5.x)
- harmony
- brms (with a working Stan backend; cmdstanr recommended)
- celda (DecontX)
- Matrix, dplyr, ggplot2, patchwork

## Input data format

`01_preprocessing.R` expects one Seurat `.rds` object per sample in `data/`,
each carrying the metadata columns `donor_id`, `group` (`"healthy"` or `"T2D"`),
and `study`. Ambient RNA correction with DecontX is applied per sample during
construction of these objects.

## Reproducing the figures

The model outputs needed to rebuild the figures are provided in `results/`
(`multistudy_all_genes_results.csv`, `celltype_specificity.csv`, and the
pseudobulk tables). With the clustered object `combined_full_clustered.rds`
present, `R/05_figures.R` regenerates all figures.

## Citation

If you use this code, please cite the associated manuscript. Citation details
will be added on publication.

## License

MIT. See `LICENSE`.
