# Integrated scRNA-seq view of human endometrium across studies

Quality control, integration and annotation of nine downsampled 10x Chromium samples from the Marečková et al. (2024) endometrial atlas. The samples come from three studies (Huang, Wang, GarciaAlonso; three samples each) and cover proliferative and secretory cycle phases.

**To review the analysis, open `analysis.html` in a browser.** It contains all code, plots, tables, a short explanation of each step, and a summary of findings, decisions, limitations and references. It was rendered from `analysis.Rmd`, which runs from start to finish in a clean R session.

## Repository contents

| File | Description |
|---|---|
| `analysis.Rmd` | Full analysis as one R Markdown notebook (runs in order) |
| `analysis.html` | Rendered notebook and report (self-contained; open in any browser) |
| `results/cell_annotations.csv` | One row per retained cell: barcode, sample, study, phase, cluster, cell type, major lineage, flags |
| `results/qc_retention_by_sample.csv` | Cells in, cells removed (by reason), cells kept, per sample |
| `results/integration_metrics.csv` | Mixing and conservation metrics, unintegrated vs Harmony |
| `results/integration_metrics_by_lineage.csv` | Sample, study and phase mixing within each lineage |
| `results/label_summary.csv` | Cells, samples, studies, doublet % and uncertain-label % per cell type |
| `results/celltype_by_dataset.csv` | Cell counts per cell type and study |
| `results/sessionInfo.txt` | R session and package versions used for the rendered results |
| `results/endometrium_integrated_seurat.rds` | Not in the repo (272 MB). Created in `results/` when `analysis.Rmd` is rendered with the raw data |

Input data are not included. Place `matrices.tar` and `sample_metadata.tsv` in the project folder before running (see below).

## Software and versions

Rendered with R 4.4.0 (aarch64-apple-darwin20, macOS) and Bioconductor 3.19.

| Package | Version | Use |
|---|---|---|
| Seurat / SeuratObject | 5.3.0 / 5.2.0 | Object, normalization, PCA, UMAP, clustering, markers |
| harmony | 1.2.4 | Integration (batch = study) |
| scDblFinder | 1.18.0 | Doublet scores (flag only) |
| SingleCellExperiment | 1.26.0 | Input format for scDblFinder |
| UCell | 2.8.0 | Lineage marker scores |
| lisi | 1.0 | Integration metrics (iLISI, cLISI) |
| clustree | 0.5.1 | Resolution selection |
| dittoSeq | 1.16.0 | Final UMAPs |
| Scillus / clusterProfiler | 0.5.0 / 4.12.6 | GO enrichment for one cluster |
| uwot | 0.2.3 | UMAP backend |
| Matrix, dplyr, tidyr, readr, tibble, ggplot2, patchwork, ggpubr, pheatmap | see `results/sessionInfo.txt` | Data handling and plotting |
| rmarkdown / knitr | 2.29 / 1.50 | Rendering |

The full list is in `results/sessionInfo.txt` and at the end of `analysis.html`.

## Installation

```r
install.packages(c("Seurat", "harmony", "clustree", "ggpubr", "pheatmap", "patchwork",
                   "dplyr", "tidyr", "readr", "tibble", "ggplot2", "rmarkdown", "remotes", "BiocManager"))
BiocManager::install(c("scDblFinder", "SingleCellExperiment", "UCell", "dittoSeq",
                       "clusterProfiler", "org.Hs.eg.db"))
remotes::install_github("immunogenomics/lisi")
remotes::install_github("xmc811/Scillus")
```

Rendering also needs pandoc (bundled with RStudio). On Apple Silicon Macs, if RStudio's pandoc fails with "Bad CPU type", install pandoc with `brew install pandoc` or install Rosetta.

## How to run

1. Put `analysis.Rmd`, `matrices.tar` and `sample_metadata.tsv` in one folder. The tar file is unpacked automatically to `data_raw/matrices/` on first run.
2. Render in a clean environment, pointing the `base` parameter to that folder:

```r
base <- "/path/to/folder"
rmarkdown::render(file.path(base, "analysis.Rmd"),
                  params = list(base = base),
                  knit_root_dir = base, output_dir = base, envir = new.env())
```

Outputs: `analysis.html` in the folder, and all tables plus the Seurat object in `results/`.

## Random seeds and determinism

- `SEED = 100` is set at the start and passed to every random step: scDblFinder, PCA, UMAP, clustering and Harmony.
- Clusters, labels and metrics are reproducible with the versions above. UMAP layouts can shift or rotate slightly across machines because uwot can run multithreaded; the cluster structure does not change.

## Resource requirements

- About 11,600 input cells and 17,700 shared genes. A laptop with 16 GB RAM is sufficient; 8 GB may work but is tight during scDblFinder and FindAllMarkers.
- Single core. Expect roughly 20 to 40 minutes for a full render. scDblFinder, LISI and FindAllMarkers are the slowest steps.

## Key parameters

| Parameter | Value | Reason (details in `analysis.html`) |
|---|---|---|
| Minimum genes per cell | 1000 | Shared knee and gap below it in all samples (upstream atlas filtering) |
| Maximum % mitochondrial | 20 | Shared inflection in all samples; MAD-based cutoffs reported for comparison |
| Doublets, low complexity | Flagged, not removed | Doublet prior unreliable after downsampling; low complexity tracks secretory biology |
| Variable genes | 2500 per sample, combined (2,492 after exclusions) | Avoids study-driven gene selection |
| PCs | 30 | Elbow plot |
| Integration | Harmony, batch = study (`dataset`), theta = 2 | Sample-level correction merged proliferative and secretory stroma |
| Clustering resolution | 0.3 | clustree stability; no single-sample splitting of main populations |

## Expected outputs

- 11,220 of 11,589 cells retained after QC (96.8%); 17,736 genes shared across samples.
- Integration (normalized iLISI, study): 0.005 unintegrated vs 0.376 after Harmony. Mid-secretory stroma from two studies (positive control): mixing 0.526 vs 0.916. Lineage merging (cLISI fraction): 0.021 vs 0.024.
- 12 clusters (C1 to C12) annotated as: stroma (MMP11+ SFRP4+; decidualizing DKK1+), epithelium (IHH+ MMP26+; secretory PAEP+), ciliated epithelium, endothelium, perivascular cells, T cells, NK/uNK cells, myeloid cells and cycling cells (assigned to their lineage). Cluster C10 comes from one sample (S06) and is labelled as C3-like epithelium, with a `sample_specific` flag.

## Representations in the saved object

| Slot | Content |
|---|---|
| `RNA` layer `counts` | Original integer counts (shared genes, QC-passed cells), uncorrected |
| `RNA` layer `data` | Log-normalized (scale factor = median UMIs per cell), uncorrected |
| `RNA` layer `scale.data` | Scaled variable genes, used for PCA only |
| Reduction `pca_unint`, `umap_unint` | Unintegrated embedding |
| Reduction `harmony`, `umap_harmony` | Harmony-corrected embedding (embedding only; counts untouched) |

Use `counts` or `data` for expression analysis. The corrected embeddings are for visualization, neighbours and clustering only.

## Scope

This is a small, downsampled selection (nine samples). No donor-level or disease-level conclusions are drawn.
