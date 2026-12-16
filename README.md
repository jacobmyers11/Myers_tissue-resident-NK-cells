# Klf2 expression in mouse bone marrow NK cells and ILCs

These scripts reproduce the single-cell analyses for Figure 2A–D and Supplemental Figure 2A–B of *Tissue resident NK cells emerge in the absence of KLF2* (Myers et al.). They use all 19,961 cells from the three pooled cohorts in [GEO GSE256395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE256395).

| Panels | Script | Output |
| --- | --- | --- |
| 2A | `run_analysis.R` | Atlas with the nine published population labels |
| 2B–C | `run_analysis.R` | Expression UMAPs and violin plots for *Ncr1* and *Klf2* |
| S2A–B | `run_analysis.R` | Expression UMAPs and violin plots for *Zeb2*, *Tbx21*, *Eomes* and *Foxo1* |
| 2D | `score.py` | Pearson correlations between *Klf2* and each of the four transcription factors within each population |

## Run the analyses

Download or clone the repository. Keep the three compressed files in `data/`. Both scripts run independently and write to `results/`. Run the following commands from the repository root.

```sh
Rscript run_analysis.R
python3 -m pip install -r requirements.txt
python3 score.py
```

The R script uses base R and the standard PDF graphics device. The original R analysis used R 4.3.3. These figure-specific scripts were checked with R 4.6.0 (webR) and Python 3.12. The Python versions in `requirements.txt` specify the packages used for that check.

Each script writes separate panel PDFs. The R script also exports `violin_summaries.csv`, `feature_scales.csv` and `R_session.txt`. The Python script exports `Fig2D_pearson.csv` with full-precision coefficients. Figures assembled for publication may differ in typography, panel placement and axis spacing.

## Data and provenance

Liang Z et al. [Eomes expression identifies the early bone marrow precursor to classical NK cells](https://doi.org/10.1038/s41590-024-01861-6). *Nature Immunology*. 2024, 25, 1172–1182. See also the [original authors’ analysis archive](https://doi.org/10.5281/zenodo.10892070).

The analysis starts from three per-cell tables exported from the public processed Seurat object, `GSE256395_processed_sc_obj.rds.gz`. The full object is available through GEO. Each table has one row per cell and a unique `cell_barcode` key.

| Input | Fields used |
| --- | --- |
| `data/cell_metadata.csv.gz` | Sample and population from the deposited metadata (`sample`, `annotated_clusters`) and both coordinates from the saved UMAP embedding (`UMAP_1`, `UMAP_2`) |
| `data/selected_gene_expression_SCT.csv.gz` | *Ncr1*, *Klf2*, *Zeb2*, *Tbx21* and *Eomes* from a 42-gene export of the SCT assay’s `data` slot |
| `data/Foxo1.csv.gz` | *Foxo1* from the same SCT assay and slot, exported separately |

To trace the inputs to the deposited object, match each barcode to its metadata row, the corresponding row of the saved UMAP embedding and the corresponding column of the SCT expression matrix. The expression tables store genes as columns. The deposited values already represent the natural logarithm of one plus the SCT-corrected count. Both scripts use them directly and retain zeros.

## Analysis details and checks

- **UMAP.** The atlas retains the published coordinates and assignments. Each gene uses its own 99th percentile across all cells as the upper color limit. Zero is gray. The color limit affects the display only.
- **Violin plots.** Each population uses a Gaussian kernel density estimate with bandwidth 0.18 times its sample standard deviation, evaluated at 256 points over the observed range. Widths are scaled separately. White dots mark medians, black bars show interquartile ranges, and cell counts appear above each violin.
- **Pearson correlations.** Within each population, the three samples are pooled and each cell contributes a paired observation. The heatmap shows the unadjusted Pearson coefficient for each gene pair, rounded to two decimals. These are descriptive cell-level associations. Cells from the same pool share a biological sample.
- **Expected results.** There are nine populations, six plotted genes, 54 violin summaries and 36 correlations. For the 2,039 mature NK cells, the correlations with *Klf2* are 0.25 for *Zeb2*, −0.02 for *Foxo1*, 0.12 for *Tbx21* and −0.08 for *Eomes*.

These are figure-specific versions of the original analysis scripts. They omit exploratory trajectories, module scores, positivity comparisons and correlations across population means. The input tables are unchanged.
