Integrated single-cell RNA-seq view of human endometrium across studies
================
Prashant
2026-12-02

- [Overview](#overview)
- [0. Setup](#0-setup)
- [1. Feature identifiers](#1-feature-identifiers)
- [2. Counts and QC metrics on each sample’s full gene
  set](#2-counts-and-qc-metrics-on-each-samples-full-gene-set)
- [3. Merged object](#3-merged-object)
- [4. Exploratory QC](#4-exploratory-qc)
- [5. Thresholds and retention](#5-thresholds-and-retention)
- [6. Doublets](#6-doublets)
- [7. Normalization, variable genes and
  PCA](#7-normalization-variable-genes-and-pca)
- [8. Unintegrated view](#8-unintegrated-view)
- [9. Lineage reference labels (before
  integration)](#9-lineage-reference-labels-before-integration)
- [10. Integration with Harmony (batch =
  dataset)](#10-integration-with-harmony-batch--dataset)
- [11. Integration metrics](#11-integration-metrics)
- [12. Choosing the clustering
  resolution](#12-choosing-the-clustering-resolution)
- [13. Final clusters](#13-final-clusters)
- [14. Cluster markers](#14-cluster-markers)
- [15. Cell-type labels](#15-cell-type-labels)
- [16. Label uncertainty](#16-label-uncertainty)
- [17. Final UMAPs (Mini atlas)](#17-final-umaps-mini-atlas)
- [18. Marker evidence and contributions by sample and
  study](#18-marker-evidence-and-contributions-by-sample-and-study)
- [19. Outputs](#19-outputs)
- [Summary](#summary)
  - [Findings](#findings)
  - [Decisions](#decisions)
  - [Limitations](#limitations)
  - [What I would change with more
    data](#what-i-would-change-with-more-data)
  - [References](#references)
- [Session info](#session-info)

# Overview

**Input.** Nine 10x Chromium count matrices (S01 to S09) and a sample
sheet. The samples come from three studies (Huang, Wang, GarciaAlonso;
three samples each) and cover proliferative and secretory cycle phases.
Every study contributes both phases, which makes it possible to separate
study effects from cycle biology.

**Aim.** Build one integrated view, remove technical variation between
studies while keeping cycle-phase biology, annotate the main stromal,
epithelial, endothelial, perivascular and immune populations, and state
the uncertainty of each step.

**Reproducibility.** All random steps use `SEED = 100`. Knit with
`rmarkdown::render("analysis.Rmd", params = list(base = "/path/to/folder"))`,
where the folder contains `matrices.tar` and `sample_metadata.tsv`.
Outputs are written to `results/` in the same folder.

# 0. Setup

Packages, the random seed, the number of principal components and fixed
colour palettes are set once here. Helper functions keep plotting
consistent across sections.

``` r
SEED  <- 100
NDIMS <- 30
set.seed(SEED)
pkgs <- c("Seurat", "Matrix", "ggplot2", "dplyr", "tidyr", "readr", "tibble", "patchwork",
          "scDblFinder", "SingleCellExperiment", "UCell", "harmony", "lisi", "clustree")
invisible(sapply(pkgs, library, character.only = TRUE))
theme_set(theme_classic())

base <- params$base
mdir <- file.path(base, "data_raw/matrices")
if (!dir.exists(mdir)) untar(file.path(base, "matrices.tar"), exdir = file.path(base, "data_raw"))

meta    <- readr::read_tsv(file.path(base, "sample_metadata.tsv"), col_types = readr::cols(.default = "c"))
samples <- sort(list.files(mdir))
stopifnot(setequal(samples, meta$sample_id))

samp_cols    <- setNames(c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "darkgoldenrod",
                           "#0072B2", "#D55E00", "#CC79A7", "grey70"), samples)
dataset_cols <- c(GarciaAlonso = "#E64B35", Huang = "#00A087", Wang = "#3C5488")
phase_cols   <- c(Proliferative = "#F39B7F", Secretory = "#4DBBD5")
lineage_cols <- c(Stromal = "#E377C2", Perivascular = "#8C564B", Endothelial = "#BCBD22",
                  Epithelial = "#2CA02C", Ciliated = "#17BECF", Immune = "#1F77B4")
clust_pal    <- c("#1F78B4", "#33A02C", "#E31A1C", "#FF7F00", "#6A3D9A", "#B15928", "#A6CEE3", "#B2DF8A",
                  "#FB9A99", "#FDBF6F", "#CAB2D6", "#FFD92F", "#8DD3C7", "#BEBADA", "#80B1D3", "#FDB462",
                  "#B3DE69", "#FCCDE5", "#666666", "#BC80BD")
feat_cols    <- c("grey85", "#B2182B")

pal_for   <- \(lv) setNames(rep_len(clust_pal, length(lv)), lv)
relabel_C <- \(x) { i <- as.integer(as.character(x)) + 1L
factor(paste0("C", i), levels = paste0("C", sort(unique(i)))) }
dp <- function(red, var, cols, title = var, label = FALSE) {
  DimPlot(seu, reduction = red, group.by = var, cols = cols, shuffle = TRUE, seed = SEED,
          pt.size = 0.3, label = label, label.size = 3.5, repel = TRUE) + ggtitle(title) + NoAxes()
}

print(meta, n = Inf, width = Inf)
```

    ## # A tibble: 9 × 7
    ##   sample_id dataset      n_barcodes_provided `Binary Stage` Stage               Age   assay_platform       
    ##   <chr>     <chr>        <chr>               <chr>          <chr>               <chr> <chr>                
    ## 1 S01       Huang        1558                Secretory      Secretory Mid       29    10x Genomics Chromium
    ## 2 S02       Huang        1566                Proliferative  Proliferative Early 24    10x Genomics Chromium
    ## 3 S03       Huang        1566                Proliferative  Proliferative       32    10x Genomics Chromium
    ## 4 S04       Wang         1025                Secretory      Secretory Early     18-34 10x Genomics Chromium
    ## 5 S05       Wang         1562                Secretory      Secretory Early-Mid 18-34 10x Genomics Chromium
    ## 6 S06       Wang         783                 Proliferative  Proliferative       18-34 10x Genomics Chromium
    ## 7 S07       GarciaAlonso 1557                Proliferative  Proliferative       35    10x Genomics Chromium
    ## 8 S08       GarciaAlonso 1198                Proliferative  Proliferative       26    10x Genomics Chromium
    ## 9 S09       GarciaAlonso 774                 Secretory      Secretory Mid       29    10x Genomics Chromium

**Metadata notes.** Age is given only as a range (18-34) for the Wang
samples, so it is described but not used as a covariate.

# 1. Feature identifiers

Each `features.tsv.gz` holds an Ensembl ID and a gene symbol. Counts are
keyed by symbol, so the checks below confirm that symbols are unique
within each sample (no merging of duplicate symbols needed), count
missing Ensembl IDs, and test whether all samples share the same gene
list. A symbol-to-Ensembl table is kept so IDs can be recovered later.

``` r
feat <- lapply(samples, \(s) readr::read_tsv(file.path(mdir, s, "features.tsv.gz"),
                                             col_names = c("ensembl", "symbol"), show_col_types = FALSE))
names(feat) <- samples
feat_summary <- tibble::tibble(sample_id       = samples,
                               n_features      = sapply(feat, nrow),
                               dup_symbols     = sapply(feat, \(f) sum(duplicated(f$symbol))),
                               missing_ensembl = sapply(feat, \(f) sum(f$ensembl == "nan")),
                               same_as_first   = sapply(feat, \(f) setequal(f$symbol, feat[[1]]$symbol)),
                               n_mt_genes      = sapply(feat, \(f) sum(grepl("^MT-", f$symbol))))
print(feat_summary)
```

    ## # A tibble: 9 × 6
    ##   sample_id n_features dup_symbols missing_ensembl same_as_first n_mt_genes
    ##   <chr>          <int>       <int>           <int> <lgl>              <int>
    ## 1 S01            17736           0            1224 TRUE                  13
    ## 2 S02            17736           0            1224 TRUE                  13
    ## 3 S03            17736           0            1224 TRUE                  13
    ## 4 S04            17736           0            1224 TRUE                  13
    ## 5 S05            17736           0            1224 TRUE                  13
    ## 6 S06            17736           0            1224 TRUE                  13
    ## 7 S07            17736           0            1224 TRUE                  13
    ## 8 S08            17736           0            1224 TRUE                  13
    ## 9 S09            17736           0            1224 TRUE                  13

``` r
gene_map <- dplyr::bind_rows(feat) |> dplyr::filter(ensembl != "nan") |> dplyr::distinct(symbol, ensembl)
rm(feat)
```

# 2. Counts and QC metrics on each sample’s full gene set

QC metrics (UMIs, genes, % mitochondrial) are computed per sample
**before** restricting to genes shared by all samples, so they are not
deflated by genes lost in the intersection. The checks confirm integer
counts (raw, not normalized), cell numbers matching the sample sheet,
and unique barcodes across samples.

``` r
mats <- setNames(lapply(samples, \(s) Read10X(file.path(mdir, s), gene.column = 2)), samples)

qc_full <- dplyr::bind_rows(lapply(samples, \(s) {
  m <- mats[[s]]; tot <- Matrix::colSums(m)
  tibble::tibble(barcode = colnames(m), sample_id = s,
                 nCount_full   = tot,
                 nFeature_full = Matrix::colSums(m > 0),
                 pct_mt_full   = 100 * Matrix::colSums(m[grepl("^MT-", rownames(m)), , drop = FALSE]) / tot)
}))

input_summary <- qc_full |>
  dplyr::group_by(sample_id) |>
  dplyr::summarise(n_cells = dplyr::n(), min_umi = min(nCount_full), median_umi = median(nCount_full),
                   min_genes = min(nFeature_full), median_genes = median(nFeature_full)) |>
  dplyr::left_join(meta, by = "sample_id")
print(input_summary, width = Inf)
```

    ## # A tibble: 9 × 12
    ##   sample_id n_cells min_umi median_umi min_genes median_genes dataset      n_barcodes_provided `Binary Stage` Stage               Age   assay_platform       
    ##   <chr>       <int>   <dbl>      <dbl>     <int>        <dbl> <chr>        <chr>               <chr>          <chr>               <chr> <chr>                
    ## 1 S01          1558      17     16230.        17        3594  Huang        1558                Secretory      Secretory Mid       29    10x Genomics Chromium
    ## 2 S02          1566      42     14720         41        3670. Huang        1566                Proliferative  Proliferative Early 24    10x Genomics Chromium
    ## 3 S03          1566      43     14664         40        3748  Huang        1566                Proliferative  Proliferative       32    10x Genomics Chromium
    ## 4 S04          1025      10     10347         10        3284  Wang         1025                Secretory      Secretory Early     18-34 10x Genomics Chromium
    ## 5 S05          1562      44      7802.        41        2508. Wang         1562                Secretory      Secretory Early-Mid 18-34 10x Genomics Chromium
    ## 6 S06           783      35     10478         33        3125  Wang         783                 Proliferative  Proliferative       18-34 10x Genomics Chromium
    ## 7 S07          1557      31      7583         28        2353  GarciaAlonso 1557                Proliferative  Proliferative       35    10x Genomics Chromium
    ## 8 S08          1198      69     13106.        62        3526. GarciaAlonso 1198                Proliferative  Proliferative       26    10x Genomics Chromium
    ## 9 S09           774      31      9982.        30        2542. GarciaAlonso 774                 Secretory      Secretory Mid       29    10x Genomics Chromium

``` r
stopifnot(all(sapply(mats, \(m) all(m@x == round(m@x)))),
          all(input_summary$n_cells == as.integer(input_summary$n_barcodes_provided)),
          anyDuplicated(qc_full$barcode) == 0)

shared <- Reduce(intersect, lapply(mats, rownames))
cat("Shared genes:", length(shared), "\n"); print(sapply(mats, nrow) - length(shared))
```

    ## Shared genes: 17736

    ## S01 S02 S03 S04 S05 S06 S07 S08 S09 
    ##   0   0   0   0   0   0   0   0   0

17736 genes are shared by all samples and used for the merged object.

# 3. Merged object

Samples are merged without any filtering at creation. Metadata (study,
phase, stage, age) is joined by barcode. Ribosomal %, haemoglobin % and
complexity (log10 genes / log10 UMIs) are added as extra QC descriptors.

``` r
seu <- merge(CreateSeuratObject(mats[[1]][shared, ], project = samples[1]),
             lapply(samples[-1], \(s) CreateSeuratObject(mats[[s]][shared, ], project = s)))
seu[["RNA"]] <- JoinLayers(seu[["RNA"]])
rm(mats); invisible(gc())

md <- tibble::tibble(barcode = colnames(seu)) |>
  dplyr::left_join(qc_full, by = "barcode") |>
  dplyr::left_join(dplyr::select(meta, sample_id, dataset, phase = `Binary Stage`, stage = Stage, age = Age),
                   by = "sample_id")
stopifnot(identical(md$barcode, colnames(seu)), !anyNA(md$sample_id))
seu <- AddMetaData(seu, as.data.frame(tibble::column_to_rownames(md, "barcode")))
seu$percent.ribo <- PercentageFeatureSet(seu, pattern = "^RP[SL]")
seu$percent.hb   <- PercentageFeatureSet(seu, features = base::intersect(c("HBA1", "HBA2", "HBB"), rownames(seu)))
seu$complexity   <- log10(seu$nFeature_full) / log10(seu$nCount_full)
rm(md, qc_full)
```

# 4. Exploratory QC

Cell numbers, sequencing depth and QC distributions are shown per
sample. Ordered (inflection) curves show where quality drops, and the
gap table counts cells just below and above the knee.

``` r
qc <- seu@meta.data

p_n <- qc |> dplyr::count(sample_id) |>
  ggplot(aes(sample_id, n)) + geom_col(fill = "grey70") +
  geom_text(aes(label = n), vjust = -0.3, size = 3.5, color = "steelblue") +
  labs(x = NULL, y = "Cells", title = "Cells per sample")
p_depth <- ggplot(qc, aes(sample_id, nCount_full)) +
  geom_boxplot(fill = "grey70", outlier.size = 0.4) + scale_y_log10() +
  labs(x = NULL, y = "UMIs per cell (log10)", title = "Sequencing depth")
p_n | p_depth
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/qc-overview-1.png)<!-- -->

``` r
qc |>
  dplyr::select(sample_id, nFeature_full, pct_mt_full, percent.ribo, complexity) |>
  tidyr::pivot_longer(-sample_id, names_to = "metric", values_to = "value") |>
  ggplot(aes(sample_id, value)) + geom_boxplot(fill = "grey70", outlier.size = 0.3) +
  facet_wrap(~ metric, scales = "free_y", ncol = 2) + labs(x = NULL, y = NULL)
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/qc-distributions-1.png)<!-- -->

``` r
qc_rank <- qc |>
  dplyr::group_by(sample_id) |>
  dplyr::mutate(rank_genes = rank(nFeature_full, ties.method = "first") / dplyr::n(),
                rank_mt    = rank(pct_mt_full,  ties.method = "first") / dplyr::n()) |>
  dplyr::ungroup()
(ggplot(qc_rank, aes(rank_genes, nFeature_full, color = sample_id)) + geom_line() + scale_y_log10() +
    scale_color_manual(values = samp_cols) + labs(x = "Cell rank", y = "Genes per cell (log10)")) |
  (ggplot(qc_rank, aes(rank_mt, pct_mt_full, color = sample_id)) + geom_line() +
     scale_color_manual(values = samp_cols) + labs(x = "Cell rank", y = "% mitochondrial")) +
  plot_layout(guides = "collect")
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/qc-inflection-1.png)<!-- -->

``` r
qc |>
  dplyr::mutate(gene_bin = cut(nFeature_full, c(0, 250, 500, 750, 900, 1000, 1100, 1250, 1500, Inf), right = FALSE)) |>
  dplyr::count(sample_id, gene_bin) |>
  tidyr::pivot_wider(names_from = gene_bin, values_from = n, values_fill = 0) |>
  print(width = Inf)
```

    ## # A tibble: 9 × 10
    ##   sample_id `[0,250)` `[250,500)` `[500,750)` `[750,900)` `[900,1e+03)` `[1e+03,1.1e+03)` `[1.1e+03,1.25e+03)` `[1.25e+03,1.5e+03)` `[1.5e+03,Inf)`
    ##   <chr>         <int>       <int>       <int>       <int>         <int>             <int>                <int>                <int>           <int>
    ## 1 S01              13           8           4           1             6                 7                   20                   54            1445
    ## 2 S02              10          12           4           4             6                35                   68                   87            1340
    ## 3 S03              14           7           4           2             6                10                   39                   73            1411
    ## 4 S04               7           5           3           3             8                12                   23                   37             927
    ## 5 S05              13           8           6           2            22                24                   23                   42            1422
    ## 6 S06               7           7           1           0            19                20                   37                   56             636
    ## 7 S07               8          11           6           2            10                18                   40                  143            1319
    ## 8 S08               8           3           4           0             3                15                   19                   62            1084
    ## 9 S09               7           7           3           0             7                15                   25                   48             662

**Interpretation.** All nine samples show the same hard edge at about
1000 genes and the same ceiling at about 20% mitochondrial reads, and
cell numbers are capped near 1,560 per sample. The inputs were therefore
already filtered by the atlas pipeline and then downsampled. The few
barcodes below the knee form a separate, sparse group, not a tail of the
main distribution.

**What this means.** Empty droplets cannot be modelled (EmptyDrops) and
ambient RNA cannot be estimated from empty droplets (SoupX), because raw
droplet matrices are not provided. Prior filtering also means that cell
numbers and composition per sample reflect upstream choices and
downsampling, not tissue biology.

# 5. Thresholds and retention

Cutoffs are placed at the discontinuity seen in section 4, which is
shared by all samples: fewer than 1000 genes or more than 20%
mitochondrial reads. No upper gene cutoff is used (doublets are handled
in section 6). Low complexity is flagged only, because it tracks
secretory samples (cells dominated by a few highly expressed secretory
genes), not poor quality.

Per-sample median ± 3 MAD thresholds are reported for comparison but not
applied. They are estimated on distributions already truncated by
upstream QC, and mitochondrial content differs by cell type (higher in
epithelium), so per-sample MAD cutoffs would remove good cells in
low-mito samples.

``` r
MIN_GENES <- 1000; MAX_MT <- 20; LOW_CX <- 0.80

seu$fail_genes <- seu$nFeature_full < MIN_GENES
seu$fail_mt    <- seu$pct_mt_full  > MAX_MT
seu$low_cx     <- seu$complexity   < LOW_CX
seu$qc_pass    <- !(seu$fail_genes | seu$fail_mt)

ggplot(seu@meta.data, aes(nFeature_full, pct_mt_full, color = qc_pass)) +
  geom_point(size = 0.4, alpha = 0.5) + scale_x_log10() +
  geom_vline(xintercept = MIN_GENES, linetype = "dashed", color = "red") +
  geom_hline(yintercept = MAX_MT, linetype = "dashed", color = "blue") +
  scale_color_manual(values = c(`TRUE` = "grey40", `FALSE` = "red")) +
  facet_wrap(~ sample_id) + labs(x = "Genes per cell (log10)", y = "% mitochondrial")
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/qc-thresholds-1.png)<!-- -->

``` r
qc_table <- seu@meta.data |>
  dplyr::group_by(sample_id, dataset, phase) |>
  dplyr::summarise(n_input = dplyr::n(), fail_genes = sum(fail_genes), fail_mt = sum(fail_mt),
                   low_cx_kept = sum(low_cx & qc_pass), n_kept = sum(qc_pass),
                   pct_kept = round(100 * mean(qc_pass), 1), .groups = "drop")
print(qc_table)
```

    ## # A tibble: 9 × 9
    ##   sample_id dataset      phase         n_input fail_genes fail_mt low_cx_kept n_kept pct_kept
    ##   <chr>     <chr>        <chr>           <int>      <int>   <int>       <int>  <int>    <dbl>
    ## 1 S01       Huang        Secretory        1558         32      24          29   1518     97.4
    ## 2 S02       Huang        Proliferative    1566         36      24           6   1519     97  
    ## 3 S03       Huang        Proliferative    1566         33      21          10   1527     97.5
    ## 4 S04       Wang         Secretory        1025         26      14           0    993     96.9
    ## 5 S05       Wang         Secretory        1562         51      24           0   1499     96  
    ## 6 S06       Wang         Proliferative     783         34       6           3    748     95.5
    ## 7 S07       GarciaAlonso Proliferative    1557         37      16           0   1517     97.4
    ## 8 S08       GarciaAlonso Proliferative    1198         18      34           6   1159     96.7
    ## 9 S09       GarciaAlonso Secretory         774         24      21           1    740     95.6

``` r
mad_table <- seu@meta.data |>
  dplyr::group_by(sample_id) |>
  dplyr::summarise(genes_lo_mad = round(10^(median(log10(nFeature_full)) - 3 * mad(log10(nFeature_full)))),
                   mt_hi_mad    = round(median(pct_mt_full) + 3 * mad(pct_mt_full), 1),
                   n_fail_mad   = sum(nFeature_full < genes_lo_mad | pct_mt_full > mt_hi_mad),
                   n_fail_fixed = sum(!qc_pass), .groups = "drop")
print(mad_table)
```

    ## # A tibble: 9 × 5
    ##   sample_id genes_lo_mad mt_hi_mad n_fail_mad n_fail_fixed
    ##   <chr>            <dbl>     <dbl>      <int>        <int>
    ## 1 S01               1269      19.7         77           40
    ## 2 S02               1191      15.8        172           47
    ## 3 S03               1346      12.6        198           39
    ## 4 S04               1083      17.5         68           32
    ## 5 S05                926      14.3        152           63
    ## 6 S06                292      14           36           35
    ## 7 S07                670      10.7        134           40
    ## 8 S08                686      23           21           39
    ## 9 S09                884      21.6         20           34

``` r
seu <- seu[, seu$qc_pass]
cat("Cells retained:", ncol(seu), "\n")
```

    ## Cells retained: 11220

11220 of 11589 cells (96.8%) are retained.

# 6. Doublets

scDblFinder is run per sample on retained cells only, so empty or
damaged barcodes do not enter its artificial-doublet simulation.
Doublets are **flagged, not removed**. Because samples were downsampled,
the number of cells no longer reflects how densely the original channel
was loaded, so the expected doublet rate (the method’s prior) is
uncertain. Flagged cells are checked again per cell type in section 16.

``` r
set.seed(SEED)
sce <- scDblFinder(as.SingleCellExperiment(seu, assay = "RNA"), samples = "sample_id")
seu$dbl_class <- sce$scDblFinder.class
seu$dbl_score <- sce$scDblFinder.score
rm(sce); invisible(gc())
print(table(seu$sample_id, seu$dbl_class))
```

    ##      
    ##       singlet doublet
    ##   S01    1456      62
    ##   S02    1448      71
    ##   S03    1447      80
    ##   S04     954      39
    ##   S05    1431      68
    ##   S06     722      26
    ##   S07    1442      75
    ##   S08    1109      50
    ##   S09     714      26

# 7. Normalization, variable genes and PCA

Counts are log-normalized with the median UMI count as scale factor.
Variable genes are selected **within each sample** and then combined, so
genes that differ only between studies are not favoured. Mitochondrial,
ribosomal, haemoglobin, MALAT1, NEAT1 and XIST genes are excluded from
the variable set. Cell cycle and mitochondrial content are **not
regressed out**: proliferation is part of the proliferative phase and
mitochondrial content differs by cell type. Raw counts stay in the
`counts` layer.

``` r
seu[["RNA"]] <- split(seu[["RNA"]], f = seu$sample_id)
seu <- NormalizeData(seu, scale.factor = median(seu$nCount_RNA))
seu <- FindVariableFeatures(seu, nfeatures = 2500)
VariableFeatures(seu) <- grep("^MT-|^RP[SL]|^MALAT1$|^NEAT1$|^HB[AB]|^XIST$",
                              VariableFeatures(seu), value = TRUE, invert = TRUE)
cat("HVGs used:", length(VariableFeatures(seu)), "\n")
```

    ## HVGs used: 2492

``` r
seu <- ScaleData(seu)
seu <- RunPCA(seu, npcs = 50, reduction.name = "pca_unint", seed.use = SEED, verbose = FALSE)
seu[["RNA"]] <- JoinLayers(seu[["RNA"]])
ElbowPlot(seu, ndims = 50, reduction = "pca_unint")
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/normalize-1.png)<!-- -->

The first 30 principal components are used downstream (elbow plot).

# 8. Unintegrated view

The unintegrated embedding is the baseline for judging integration.
Clusters at low resolution (0.2) give lineage-level groups.

``` r
seu <- RunUMAP(seu, reduction = "pca_unint", dims = 1:NDIMS, reduction.name = "umap_unint",
               seed.use = SEED, verbose = FALSE)
seu <- FindNeighbors(seu, reduction = "pca_unint", dims = 1:NDIMS,
                     graph.name = c("unint_nn", "unint_snn"), verbose = FALSE)
seu <- FindClusters(seu, graph.name = "unint_snn", resolution = 0.2,
                    cluster.name = "clust_unint", random.seed = SEED, verbose = FALSE)
seu$clust_unint <- relabel_C(seu$clust_unint)
unint_cols <- pal_for(levels(seu$clust_unint))

(dp("umap_unint", "sample_id", samp_cols) | dp("umap_unint", "dataset", dataset_cols)) /
  (dp("umap_unint", "phase", phase_cols)  | dp("umap_unint", "clust_unint", unint_cols, label = TRUE))
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/unintegrated-1.png)<!-- -->

``` r
FeaturePlot(seu, reduction = "umap_unint", ncol = 5, pt.size = 0.3, order = TRUE, cols = feat_cols,
            features = c("nCount_RNA", "pct_mt_full", "dbl_score", "complexity", "PTPRC",
                         "EPCAM", "PDGFRA", "PECAM1", "ACTA2", "FOXJ1")) & NoAxes()
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/unintegrated-features-1.png)<!-- -->

``` r
seu@meta.data |>
  dplyr::count(clust_unint, dataset) |>
  ggplot(aes(clust_unint, n, fill = dataset)) + geom_col(position = "fill") +
  scale_fill_manual(values = dataset_cols) + labs(x = NULL, y = "Fraction of cells", fill = NULL)
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/unintegrated-composition-1.png)<!-- -->

**Batch structure.** Immune, endothelial and perivascular cells already
mix across studies before integration. Stroma and epithelium split by
cycle phase and partly by study; same-phase samples from different
studies (for example mid-secretory S01 and S09) already group together.
The Wang samples form sample-specific islands, so part of the batch
effect acts at sample level, and it coincides with Wang-only sub-stages
(Secretory Early and Early-Mid).

# 9. Lineage reference labels (before integration)

Lineage labels are defined on the **unintegrated** clusters with UCell
marker scores, so integration is not judged on its own clusters. Each
cluster gets the lineage with the highest mean score; the margin to the
second best shows how clear the call is.

``` r
lin_markers <- list(
  Stromal      = c("PDGFRA", "DCN", "MME"),
  Perivascular = c("RGS5", "MCAM", "NOTCH3", "MYH11"),
  Endothelial  = c("PECAM1", "VWF", "CDH5"),
  Epithelial   = c("EPCAM", "KRT8", "KRT18", "CDH1"),
  Ciliated     = c("FOXJ1", "PIFO", "RSPH1", "CAPS"),
  Immune       = c("PTPRC", "CD52", "LAPTM5"))
lin_markers <- lapply(lin_markers, \(g) base::intersect(g, rownames(seu)))
seu <- UCell::AddModuleScore_UCell(seu, features = lin_markers, name = "_UCell", ncores = 1)
ucell_cols <- setNames(paste0(names(lin_markers), "_UCell"), names(lin_markers))

DotPlot(seu, features = unique(unlist(lin_markers)), group.by = "clust_unint", cols = feat_cols) + RotatedAxis()
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/lineage-reference-1.png)<!-- -->

``` r
clu_assign <- seu@meta.data |>
  dplyr::select(clust_unint, dplyr::all_of(unname(ucell_cols))) |>
  dplyr::rename(dplyr::all_of(ucell_cols)) |>
  tidyr::pivot_longer(-clust_unint, names_to = "lineage", values_to = "score") |>
  dplyr::group_by(clust_unint, lineage) |>
  dplyr::summarise(score = mean(score), n = dplyr::n(), .groups = "drop_last") |>
  dplyr::arrange(dplyr::desc(score), .by_group = TRUE) |>
  dplyr::summarise(n = dplyr::first(n), lineage_ref = dplyr::first(lineage),
                   top_score = round(dplyr::first(score), 3),
                   margin    = round(dplyr::first(score) - dplyr::nth(score, 2), 3))
print(clu_assign, n = Inf)
```

    ## # A tibble: 16 × 5
    ##    clust_unint     n lineage_ref  top_score margin
    ##    <fct>       <int> <chr>            <dbl>  <dbl>
    ##  1 C1           2232 Stromal          0.353  0.348
    ##  2 C2           1343 Stromal          0.321  0.311
    ##  3 C3           1237 Immune           0.533  0.482
    ##  4 C4           1104 Stromal          0.596  0.58 
    ##  5 C5            904 Epithelial       0.643  0.486
    ##  6 C6            854 Stromal          0.64   0.625
    ##  7 C7            573 Epithelial       0.712  0.599
    ##  8 C8            570 Endothelial      0.587  0.481
    ##  9 C9            452 Epithelial       0.573  0.43 
    ## 10 C10           435 Epithelial       0.66   0.593
    ## 11 C11           434 Perivascular     0.543  0.418
    ## 12 C12           425 Stromal          0.728  0.712
    ## 13 C13           318 Epithelial       0.674  0.586
    ## 14 C14           175 Ciliated         0.771  0.305
    ## 15 C15           142 Immune           0.465  0.429
    ## 16 C16            22 Immune           0.468  0.43

``` r
overrides <- c()
clu_assign$lineage_ref[match(names(overrides), clu_assign$clust_unint)] <- overrides
seu$lineage_ref <- clu_assign$lineage_ref[match(seu$clust_unint, clu_assign$clust_unint)]
print(table(seu$lineage_ref, seu$dataset))
```

    ##               
    ##                GarciaAlonso Huang Wang
    ##   Ciliated               43    17  115
    ##   Endothelial           137   367   66
    ##   Epithelial            533   942 1207
    ##   Immune                338   606  457
    ##   Perivascular          192   217   25
    ##   Stromal              2173  2415 1370

# 10. Integration with Harmony (batch = dataset)

Harmony corrects the PCA embedding only; counts and normalized values
are untouched and remain valid for expression analysis.

**Model choice.** Study (`dataset`) is the batch variable. During
exploration, adding sample as a second Harmony variable, at any strength
tested (theta 0, 0.5, 1, 2), mixed proliferative and secretory stroma:
phase mixing within stroma rose from about 0.52 to about 0.69, for a
modest gain in sample mixing. Cycle phase is a property of each sample,
so sample-level correction also removes phase biology. Dataset-level
correction was kept because it aligns matched biology across studies
without that loss (section 11). Phase is not used as a covariate (it is
the biology of interest), and age is incomplete.

``` r
set.seed(SEED)
seu <- harmony::RunHarmony(seu, group.by.vars = "dataset", theta = 2, reduction.use = "pca_unint",
                           dims.use = 1:NDIMS, reduction.save = "harmony", verbose = FALSE)
seu <- RunUMAP(seu, reduction = "harmony", dims = 1:NDIMS, reduction.name = "umap_harmony",
               seed.use = SEED, verbose = FALSE)

vars <- list(dataset = dataset_cols, sample_id = samp_cols, phase = phase_cols, lineage_ref = lineage_cols)
wrap_plots(c(lapply(names(vars), \(v) dp("umap_unint",   v, vars[[v]], paste("Unintegrated:", v))),
             lapply(names(vars), \(v) dp("umap_harmony", v, vars[[v]], paste("Harmony (dataset):", v)))),
           ncol = 4, guides = "collect")
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/harmony-1.png)<!-- -->

# 11. Integration metrics

LISI is computed on the embeddings (not on UMAP), for the unintegrated
PCA and the Harmony embedding.

- **iLISI** (technical mixing): effective number of samples or studies
  among a cell’s neighbours, scaled 0 (none) to 1 (all).
- **cLISI** (biological conservation): fraction of cells whose
  neighbours span more than one reference lineage (lower is better).
- **Per-lineage mixing**: iLISI within each lineage divided by the value
  expected under perfect mixing given that lineage’s sample makeup (1 =
  fully mixed). This separates good mixing in shared populations from
  mixing driven by composition.
- **Phase mixing within lineage**: overcorrection check. In stroma and
  epithelium it should stay well below 1.
- **Positive control**: mid-secretory stroma from two studies (S01, S09)
  should mix with each other after integration.

``` r
md   <- seu@meta.data
ceil <- \(x) 1 / sum(prop.table(table(x))^2)
lins <- names(which(table(md$lineage_ref) >= 100))
embs <- c(unintegrated = "pca_unint", harmony_dataset = "harmony")

eval_embedding <- function(red) {
  emb <- Embeddings(seu, red)[, 1:NDIMS]
  g   <- lisi::compute_lisi(emb, md, c("sample_id", "dataset", "lineage_ref"))
  per_lin <- dplyr::bind_rows(lapply(lins, \(L) {
    idx <- which(md$lineage_ref == L)
    l   <- lisi::compute_lisi(emb[idx, ], md[idx, ], c("sample_id", "dataset", "phase"))
    tibble::tibble(lineage = L, n_cells = length(idx),
                   mix_sample  = median(l$sample_id) / ceil(md$sample_id[idx]),
                   mix_dataset = median(l$dataset)   / ceil(md$dataset[idx]),
                   mix_phase   = median(l$phase)     / ceil(md$phase[idx]))
  }))
  ctrl <- which(md$lineage_ref == "Stromal" & md$stage == "Secretory Mid")
  ctrl_mix <- median(lisi::compute_lisi(emb[ctrl, ], md[ctrl, ], "dataset")$dataset) / ceil(md$dataset[ctrl])
  list(cells   = tibble::tibble(lineage = md$lineage_ref, iLISI_sample = g$sample_id,
                                iLISI_dataset = g$dataset, cLISI = g$lineage_ref),
       lineage = per_lin, ctrl = ctrl_mix)
}
res <- lapply(embs, eval_embedding)

int_summary <- dplyr::bind_rows(lapply(names(res), \(e) tibble::tibble(
  embedding          = e,
  iLISI_sample_norm  = (median(res[[e]]$cells$iLISI_sample)  - 1) / (dplyr::n_distinct(md$sample_id) - 1),
  iLISI_dataset_norm = (median(res[[e]]$cells$iLISI_dataset) - 1) / (dplyr::n_distinct(md$dataset) - 1),
  cLISI_frac_mixed   = mean(res[[e]]$cells$cLISI > 1.05),
  ctrl_secMid_stroma = res[[e]]$ctrl))) |>
  dplyr::mutate(dplyr::across(-embedding, \(x) round(x, 3)))
print(int_summary)
```

    ## # A tibble: 2 × 5
    ##   embedding       iLISI_sample_norm iLISI_dataset_norm cLISI_frac_mixed ctrl_secMid_stroma
    ##   <chr>                       <dbl>              <dbl>            <dbl>              <dbl>
    ## 1 unintegrated                0.004              0.005            0.021              0.526
    ## 2 harmony_dataset             0.119              0.376            0.024              0.916

``` r
lisi_lineage <- dplyr::bind_rows(lapply(res, `[[`, "lineage"), .id = "embedding") |>
  dplyr::mutate(dplyr::across(dplyr::starts_with("mix_"), \(x) round(x, 2)))
print(tidyr::pivot_wider(lisi_lineage, id_cols = c(lineage, n_cells), names_from = embedding,
                         values_from = c(mix_sample, mix_dataset, mix_phase)), width = Inf)
```

    ## # A tibble: 6 × 8
    ##   lineage      n_cells mix_sample_unintegrated mix_sample_harmony_dataset mix_dataset_unintegrated mix_dataset_harmony_dataset mix_phase_unintegrated
    ##   <chr>          <int>                   <dbl>                      <dbl>                    <dbl>                       <dbl>                  <dbl>
    ## 1 Ciliated         175                    0.59                       0.67                     0.69                        0.92                   0.68
    ## 2 Endothelial      570                    0.45                       0.53                     0.67                        0.83                   0.78
    ## 3 Epithelial      2682                    0.14                       0.18                     0.37                        0.45                   0.5 
    ## 4 Immune          1401                    0.3                        0.39                     0.52                        0.71                   0.72
    ## 5 Perivascular     434                    0.41                       0.47                     0.7                         0.82                   0.79
    ## 6 Stromal         5958                    0.14                       0.27                     0.35                        0.66                   0.52
    ##   mix_phase_harmony_dataset
    ##                       <dbl>
    ## 1                      0.89
    ## 2                      0.8 
    ## 3                      0.5 
    ## 4                      0.72
    ## 5                      0.79
    ## 6                      0.52

``` r
dplyr::bind_rows(lapply(res, `[[`, "cells"), .id = "embedding") |>
  ggplot(aes(embedding, iLISI_sample, fill = embedding)) + geom_boxplot(outlier.size = 0.2) +
  scale_fill_manual(values = c(unintegrated = "grey60", harmony_dataset = "#E64B35")) +
  facet_wrap(~ lineage, nrow = 1) + labs(x = NULL, y = "iLISI (sample)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/metrics-1.png)<!-- -->

# 12. Choosing the clustering resolution

Clusters are computed on the Harmony embedding across resolutions 0.1
to 1. clustree shows where clusters stay stable or start to split. For
each resolution, the table counts clusters made of more than 80% one
sample, which signals splitting by batch rather than biology.

``` r
RES_GRID <- seq(0.1, 1, by = 0.1)
seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:NDIMS,
                     graph.name = c("harm_nn", "harm_snn"), verbose = FALSE)
seu <- FindClusters(seu, graph.name = "harm_snn", resolution = RES_GRID,
                    random.seed = SEED, verbose = FALSE)

clustree::clustree(seu@meta.data, prefix = "harm_snn_res.") +
  scale_edge_color_continuous(low = "blue", high = "red")
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/clustree-1.png)<!-- -->

``` r
res_check <- dplyr::bind_rows(lapply(RES_GRID, \(r) {
  seu@meta.data |>
    dplyr::count(cl = .data[[paste0("harm_snn_res.", r)]], sample_id) |>
    dplyr::group_by(cl) |>
    dplyr::summarise(top_frac = max(n) / sum(n), size = sum(n), .groups = "drop") |>
    dplyr::summarise(resolution = r, n_clusters = dplyr::n(),
                     single_sample = sum(top_frac > 0.8), min_size = min(size))
}))
print(res_check)
```

    ## # A tibble: 10 × 4
    ##    resolution n_clusters single_sample min_size
    ##         <dbl>      <int>         <int>    <int>
    ##  1        0.1         10             0      174
    ##  2        0.2         12             1      174
    ##  3        0.3         12             1      174
    ##  4        0.4         14             1      174
    ##  5        0.5         18             2      174
    ##  6        0.6         19             3      174
    ##  7        0.7         20             4      104
    ##  8        0.8         21             5       47
    ##  9        0.9         22             5       47
    ## 10        1           22             5       47

# 13. Final clusters

Resolution 0.3 is used: the tree is stable around it, and it resolves
the main stromal, epithelial, endothelial, perivascular and immune
populations without splitting them further by sample. Clusters are named
C1, C2, and so on.

``` r
RES <- 0.3
seu$cluster <- relabel_C(seu@meta.data[[paste0("harm_snn_res.", RES)]])
Idents(seu) <- "cluster"
seu@meta.data <- dplyr::select(seu@meta.data, -dplyr::starts_with("harm_snn_res."), -dplyr::any_of("seurat_clusters"))
cluster_cols <- pal_for(levels(seu$cluster))

(dp("umap_harmony", "cluster", cluster_cols, label = TRUE) | dp("umap_harmony", "lineage_ref", lineage_cols)) /
  (dp("umap_harmony", "sample_id", samp_cols)              | dp("umap_harmony", "phase", phase_cols))
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/final-clusters-1.png)<!-- -->

``` r
seu@meta.data |>
  dplyr::count(cluster, sample_id) |>
  ggplot(aes(cluster, n, fill = sample_id)) + geom_col(position = "fill") +
  scale_fill_manual(values = samp_cols) + labs(x = NULL, y = "Fraction of cells", fill = NULL)
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/final-cluster-composition-1.png)<!-- -->

``` r
rm(list = base::setdiff(ls(), c("seu", "SEED", "NDIMS", "RES", "meta", "gene_map", "feat_summary",
                                "input_summary", "qc_table", "mad_table", "lin_markers", "clu_assign",
                                "int_summary", "lisi_lineage", "res_check", "samp_cols", "dataset_cols",
                                "phase_cols", "lineage_cols", "cluster_cols", "feat_cols", "clust_pal",
                                "pal_for", "relabel_C", "dp", "base", "params")))
invisible(gc())
```

# 14. Cluster markers

Markers are found with a Wilcoxon test on log-normalized (uncorrected)
values, keeping genes expressed in at least 20% of cluster cells and at
least 20 percentage points more often than in other cells. The heatmap
shows the average expression (row-scaled) of the top 10 markers per
cluster.

``` r
cl.markers <- FindAllMarkers(seu, min.pct = 0.2, min.diff.pct = 0.2, only.pos = TRUE, verbose = FALSE)

markers_cl <- cl.markers |>
  dplyr::filter(avg_log2FC > 1, p_val_adj < 1e-3) |>
  dplyr::group_by(cluster) |>
  dplyr::arrange(dplyr::desc(avg_log2FC), .by_group = TRUE)

top10 <- cl.markers |>
  dplyr::group_by(cluster) |>
  dplyr::slice_max(order_by = avg_log2FC, n = 10) |>
  dplyr::select(cluster, gene, avg_log2FC, pct.1, pct.2) |>
  dplyr::ungroup()

for (k in levels(factor(top10$cluster))) {
  cat(k, ": ", paste(top10$gene[top10$cluster == k], collapse = ", "), "\n")
}
```

    ## C1 :  KLK1, KLK4, CBLN1, TMEM215, SFRP4, KCNIP4-IT1, KCNIP4, PWRN1, CCBE1, MMP11 
    ## C2 :  PLA2G2A, DKK1, GABRA2, CFD, MYOCD, GPBAR1, RPRM, CHODL, CXCL13, ANGPTL1 
    ## C3 :  MMP7, AQP5, SPDEF, TRH, SLC15A2, IHH, ALPL, MMP26, SULT2B1, AC013724.1 
    ## C4 :  CYP2C9, LINC02532, TCN1, PAEP, C4BPA, COMP, AL139280.1, CLEC4E, CXCL14, SLC15A1 
    ## C5 :  IL7R, CD3G, ICOS, CD8B, SIT1, THEMIS, CD3D, BCL11B, CD8A, CD6 
    ## C6 :  KIR2DL4, ITGAD, GNLY, KLRC1, KLRF1, KLRC2, TRDC, ADGRG3, KLRC3, SH2D1B 
    ## C7 :  ACKR1, NOVA2, MYCT1, CCL14, EMCN, VWF, ECSCR, NR5A2, SELP, TM4SF18 
    ## C8 :  HIGD1B, TEX41, OR51E1, MUSTN1, SGCA, RGS5, NDUFA4L2, SEMA5B, SLC38A11, ACAN 
    ## C9 :  KIF18B, SHCBP1, CDC25C, MCM10, SKA1, POLQ, WDR62, NCAPH, FOXM1, MELK 
    ## C10 :  AC009110.1, AFF2, PIK3C2G, KIF1A, DAB1, AL034417.3, MYOCOS, HMGA2, EDN2, C6orf141 
    ## C11 :  TREM2, CLEC10A, MPEG1, LILRB4, MS4A7, C1QC, LY86, MS4A6A, TFEC, LILRB2 
    ## C12 :  LMNTD1, ANKUB1, LINC01765, ADGB, TUBA4B, FAM216B, GAS2L2, FAM92B, TMEM190, DNAH3

``` r
avg_exp <- AverageExpression(seu, assays = "RNA", features = unique(top10$gene), group.by = "cluster")$RNA
pheatmap::pheatmap(avg_exp, scale = "row", cluster_rows = TRUE, cluster_cols = TRUE,
                   show_rownames = TRUE, angle_col = 45, fontsize_row = 7,
                   treeheight_row = 5, treeheight_col = 5,
                   color = colorRampPalette(c("lightblue", "white", "firebrick"))(100),
                   main = "Top markers per cluster")
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/markers-heatmap-1.png)<!-- -->

**C10.** C10 consists only of S06 (Wang, proliferative). Its markers
overlap with C3 (MMP26, EDN2, MMP7) plus a set of long genes and lncRNAs
(DAB1, AFF2, KIF1A, AC009110.1). GO enrichment below is weak and generic
(5 to 11 genes per term; axon and chemotaxis terms driven by the long
neuronal genes) and does not identify a distinct cell type.

``` r
Scillus::plot_cluster_go(markers_cl, cluster_name = "C10", org = "human", ont = "BP")
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/c10-go-1.png)<!-- -->

# 15. Cell-type labels

Labels come from the marker evidence in section 14 and the canonical
markers in section 18.

- Stromal and epithelial subtypes are named by **marker state**, not by
  cycle phase. Early-secretory S04 groups with C1 and C3, which is
  expected before decidualization and PAEP induction.
- C2 (decidualizing stroma) and C4 (PAEP+ secretory epithelium) are each
  made of one secretory sample from every study (S01, S05, S09),
  supporting that integration kept phase biology across studies.
- C9 (cycling) is a cell state; each cycling cell keeps its
  pre-integration lineage.
- C10 is labelled as the same cell type as C3 and flagged
  `sample_specific`: same epithelial program, separated by a
  sample-level signature that dataset-level correction does not remove.

``` r
label_map <- c(C1  = "Stromal (MMP11+ SFRP4+)",  C2  = "Stromal (decidualizing, DKK1+)",
               C3  = "Epithelial (IHH+ MMP26+)", C4  = "Epithelial (secretory, PAEP+)",
               C5  = "T cells",     C6  = "NK / uNK",     C7  = "Endothelial", C8 = "Perivascular",
               C9  = "Cycling",     C10 = "Epithelial (IHH+ MMP26+)",
               C11 = "Myeloid",     C12 = "Ciliated epithelial")
major_map <- c(C1 = "Stromal", C2 = "Stromal", C3 = "Epithelial", C4 = "Epithelial",
               C5 = "Immune", C6 = "Immune", C7 = "Endothelial", C8 = "Perivascular",
               C9 = NA, C10 = "Epithelial", C11 = "Immune", C12 = "Ciliated")
stopifnot(setequal(names(label_map), levels(seu$cluster)))

cl <- as.character(seu$cluster)
seu$celltype_major  <- unname(ifelse(is.na(major_map[cl]), as.character(seu$lineage_ref), major_map[cl]))
seu$celltype        <- unname(ifelse(cl == "C9", paste("Cycling", seu$celltype_major), label_map[cl]))
seu$sample_specific <- unname(cl == "C10")

ct_cols <- c("Stromal (MMP11+ SFRP4+)"  = "#E377C2", "Stromal (decidualizing, DKK1+)" = "#9E3D8A",
             "Epithelial (IHH+ MMP26+)" = "#2CA02C", "Epithelial (secretory, PAEP+)"  = "#1B5E20",
             "Ciliated epithelial"      = "#17BECF", "Endothelial"                    = "#BCBD22",
             "Perivascular"             = "#8C564B", "T cells"                        = "#1F77B4",
             "NK / uNK"                 = "#6A3D9A", "Myeloid"                        = "#FF7F00")
cyc_lv <- sort(unique(seu$celltype[cl == "C9"]))
pcols  <- c(ct_cols, setNames(grey.colors(length(cyc_lv), start = 0.3, end = 0.7), cyc_lv))

seu$celltype       <- factor(seu$celltype, levels = base::intersect(names(pcols), unique(seu$celltype)))
seu$celltype_major <- factor(seu$celltype_major, levels = base::intersect(names(lineage_cols), unique(seu$celltype_major)))
stopifnot(!anyNA(seu$celltype), !anyNA(seu$celltype_major))
```

# 16. Label uncertainty

A cell is flagged `label_uncertain` if its strongest lineage marker
score (UCell) disagrees with its label, if the margin between its top
two lineage scores is small (\< 0.05), or if it is a predicted doublet.

``` r
uc <- as.matrix(seu@meta.data[, paste0(names(lin_markers), "_UCell")])
colnames(uc) <- names(lin_markers)
srt <- t(apply(uc, 1, sort, decreasing = TRUE))
seu$ucell_top    <- unname(colnames(uc)[max.col(uc, ties.method = "first")])
seu$ucell_margin <- unname(srt[, 1] - srt[, 2])
major_chr <- as.character(seu$celltype_major)
seu$label_uncertain <- unname((seu$ucell_top != major_chr &
                                 !(major_chr == "Ciliated" & seu$ucell_top == "Epithelial")) |
                                seu$ucell_margin < 0.05 | seu$dbl_class == "doublet")

label_summary <- seu@meta.data |>
  dplyr::group_by(celltype_major, celltype) |>
  dplyr::summarise(n_cells       = dplyr::n(),
                   n_samples     = dplyr::n_distinct(sample_id),
                   n_datasets    = dplyr::n_distinct(dataset),
                   pct_doublet   = round(100 * mean(dbl_class == "doublet"), 1),
                   pct_uncertain = round(100 * mean(label_uncertain), 1), .groups = "drop")
print(label_summary, n = Inf, width = Inf)
```

    ## # A tibble: 12 × 7
    ##    celltype_major celltype                       n_cells n_samples n_datasets pct_doublet pct_uncertain
    ##    <fct>          <fct>                            <int>     <int>      <int>       <dbl>         <dbl>
    ##  1 Stromal        Stromal (MMP11+ SFRP4+)           3707         8          3         5.5          11.2
    ##  2 Stromal        Stromal (decidualizing, DKK1+)    1973         7          3         4.3           5.5
    ##  3 Stromal        Cycling Stromal                    299         7          3        11            19.4
    ##  4 Perivascular   Perivascular                       412         9          3         4.9          18.9
    ##  5 Perivascular   Cycling Perivascular                 1         1          1         0             0  
    ##  6 Endothelial    Endothelial                        569         9          3         2.5           7  
    ##  7 Epithelial     Epithelial (IHH+ MMP26+)          1657         8          3         4.5           5  
    ##  8 Epithelial     Epithelial (secretory, PAEP+)     1029         4          3         4.3           5.7
    ##  9 Ciliated       Ciliated epithelial                174         8          3         8            15.5
    ## 10 Immune         T cells                            629         9          3         0.2           4.5
    ## 11 Immune         NK / uNK                           593         9          3         0.3          12.1
    ## 12 Immune         Myeloid                            177         9          3         4.5          14.1

# 17. Final UMAPs (Mini atlas)

``` r
ditto_umap <- function(var, cols, title, red = "umap_harmony", label = FALSE) {
  lv <- levels(factor(seu@meta.data[[var]]))
  dittoSeq::dittoDimPlot(seu, var, reduction.use = red, color.panel = unname(cols[lv]),
                         do.label = label, labels.size = 3.5, size = 0.5, show.grid.lines = TRUE,
                         shape.legend.size = 3, do.ellipse = FALSE, legend.title = "", legend.size = 2,
                         dim.1 = 1, dim.2 = 2) +
    ggtitle(title) + xlab("UMAP1") + ylab("UMAP2") + ggpubr::theme_pubr() +
    theme(legend.position = if (label) "none" else "right",
          plot.title = element_text(size = 8, face = "bold"))
}
```

``` r
ditto_umap("celltype", pcols, "~cell types", label = TRUE)
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/umap-celltypes-1.png)<!-- -->

``` r
(ditto_umap("celltype_major", lineage_cols, "~major lineages") |
   ditto_umap("dataset",      dataset_cols, "~dataset")) /
  (ditto_umap("sample_id",    samp_cols,    "~sample") |
     ditto_umap("phase",      phase_cols,   "~cycle phase"))
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/umap-panels-1.png)<!-- -->

The same final labels on the unintegrated and integrated embeddings:
before correction, each cell type sits in study-specific islands; after
correction, matched cell types from different studies overlap.

``` r
(ditto_umap("celltype", pcols,        "Unintegrated: cell types", red = "umap_unint", label = TRUE) |
   ditto_umap("celltype", pcols,      "Harmony (dataset): cell types", label = TRUE)) /
  (ditto_umap("dataset",  dataset_cols, "Unintegrated: dataset", red = "umap_unint") |
     ditto_umap("dataset", dataset_cols, "Harmony (dataset): dataset"))
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/umap-before-after-1.png)<!-- -->

# 18. Marker evidence and contributions by sample and study

``` r
canon <- base::intersect(c("PDGFRA", "MMP11", "SFRP4", "DKK1", "PLA2G2A", "EPCAM", "IHH", "MMP26", "PAEP",
                           "CXCL14", "FOXJ1", "TMEM190", "VWF", "ACKR1", "RGS5", "HIGD1B", "PTPRC",
                           "CD3D", "CD8A", "KLRC1", "GNLY", "C1QC", "MS4A7", "MKI67", "TOP2A"), rownames(seu))
DotPlot(seu, features = canon, group.by = "celltype", cols = feat_cols) + RotatedAxis() + labs(x = NULL, y = NULL)
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/dotplot-1.png)<!-- -->

``` r
comp <- seu@meta.data |> dplyr::count(celltype, sample_id, dataset)
(ggplot(comp, aes(celltype, n, fill = sample_id)) + geom_col(position = "fill") +
    scale_fill_manual(values = samp_cols) + labs(x = NULL, y = "Fraction", fill = "Sample")) /
  (ggplot(comp, aes(celltype, n, fill = dataset)) + geom_col(position = "fill") +
     scale_fill_manual(values = dataset_cols) + labs(x = NULL, y = "Fraction", fill = "Dataset")) &
  theme_classic() & theme(axis.text.x = element_text(angle = 45, hjust = 1))
```

![](/Users/prashant/Documents/CSF/analysis_files/figure-gfm/composition-1.png)<!-- -->

``` r
comp_table <- comp |>
  dplyr::count(celltype, dataset, wt = n) |>
  tidyr::pivot_wider(names_from = dataset, values_from = n, values_fill = 0)
print(comp_table, n = Inf)
```

    ## # A tibble: 12 × 4
    ##    celltype                       GarciaAlonso Huang  Wang
    ##    <fct>                                 <int> <int> <int>
    ##  1 Stromal (MMP11+ SFRP4+)                1525  1687   495
    ##  2 Stromal (decidualizing, DKK1+)          528   596   849
    ##  3 Epithelial (IHH+ MMP26+)                463   444   750
    ##  4 Epithelial (secretory, PAEP+)            71   500   458
    ##  5 Ciliated epithelial                      43    17   114
    ##  6 Endothelial                             137   366    66
    ##  7 Perivascular                            168   214    30
    ##  8 T cells                                  50   326   253
    ##  9 NK / uNK                                210   219   164
    ## 10 Myeloid                                  77    59    41
    ## 11 Cycling Perivascular                      1     0     0
    ## 12 Cycling Stromal                         143   136    20

# 19. Outputs

The cell-level table, summary tables, the Seurat object and the session
info are written to `results/`. In the saved object, `counts` holds the
original integer counts and `data` the log-normalized values (both
uncorrected); `harmony` and `umap_harmony` are corrected embeddings
only.

``` r
seu@misc$representations <- c(
  counts     = "original integer counts (shared genes, QC-passed cells), uncorrected",
  data       = "log-normalized (scale.factor = median nCount_RNA), uncorrected",
  scale.data = "scaled HVGs, used for PCA only",
  pca_unint  = "unintegrated PCA (HVGs selected per sample)",
  harmony    = "Harmony-corrected embedding (batch = dataset, theta = 2); counts untouched")
seu@misc$params <- list(SEED = SEED, NDIMS = NDIMS, RES = RES, MIN_GENES = 1000, MAX_MT = 20,
                        label_map = label_map,
                        C10_note = "S06-only, C3-like markers plus long-gene signature; labelled as C3, flagged sample_specific")

out <- file.path(base, "results")
dir.create(out, showWarnings = FALSE)

seu@meta.data |>
  tibble::rownames_to_column("barcode") |>
  dplyr::select(barcode, sample_id, dataset, phase, cluster, celltype, celltype_major,
                sample_specific, label_uncertain, dbl_class) |>
  readr::write_csv(file.path(out, "cell_annotations.csv"))
readr::write_csv(qc_table,      file.path(out, "qc_retention_by_sample.csv"))
readr::write_csv(int_summary,   file.path(out, "integration_metrics.csv"))
readr::write_csv(lisi_lineage,  file.path(out, "integration_metrics_by_lineage.csv"))
readr::write_csv(label_summary, file.path(out, "label_summary.csv"))
readr::write_csv(comp_table,    file.path(out, "celltype_by_dataset.csv"))
saveRDS(seu, file.path(out, "endometrium_integrated_seurat.rds"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
```

# Summary

## Findings

- **QC.** Inputs were already filtered and downsampled upstream (shared
  edge at about 1000 genes and 20% mitochondrial reads). Cutoffs at that
  discontinuity retained 11220 of 11589 cells. 4.4% of retained cells
  were flagged as possible doublets and kept.
- **Batch structure.** Study effects were strongest in stroma and
  epithelium and acted partly at sample level (Wang). Immune,
  endothelial and perivascular cells already mixed before integration.
- **Integration.** Harmony on dataset raised study mixing (normalized
  iLISI) from 0.005 to 0.376, and cross-study mixing of mid-secretory
  stroma (positive control) from 0.526 to 0.916. Phase mixing within
  stroma stayed at 0.52 (unintegrated 0.52), and no lineages merged
  (cLISI fraction 0.024).
- **Annotation.** 12 labels across 6 major lineages: two stromal states
  (MMP11+ SFRP4+, decidualizing DKK1+), two epithelial states (IHH+
  MMP26+, secretory PAEP+), ciliated epithelium, endothelium,
  perivascular cells, T cells, NK/uNK cells, myeloid cells and cycling
  cells. The decidualizing stroma and secretory epithelium each include
  cells from all three studies.

## Decisions

- Fixed QC cutoffs at a discontinuity shared by all samples, rather than
  per-sample MAD on truncated distributions.
- QC metrics computed on each sample’s full gene set; doublets and low
  complexity flagged, not removed.
- Variable genes selected within samples; no regression of cell cycle or
  mitochondrial content.
- Batch = study. Sample-level correction was tested during exploration
  and rejected because it merged proliferative and secretory stroma.
- Lineage reference labels fixed before integration, so metrics do not
  reward the integration for its own clusters.
- Subtypes named by marker state, not cycle phase.

## Limitations

- No raw droplet data: empty droplets and ambient RNA could not be
  modelled, and prior filtering limits QC conclusions.
- Doublet rates rely on a prior that downsampling made unreliable.
- Nine samples (three per study) and one sample per sub-stage for Wang
  secretory samples: technical and sub-stage effects cannot be fully
  separated. C10 (S06 only) is residual sample-level structure.
- Cell vs nucleus input and chemistry are not recorded.
- Cell-type proportions reflect downsampling and are not interpreted.
  Rare populations (B and plasma cells, mast cells, lymphatic
  endothelium) are not resolved at this depth.
- No donor-level or disease-level conclusions are drawn from this
  selection.

## What I would change with more data

- Raw (unfiltered) matrices to run ambient correction (SoupX or
  CellBender).
- More samples per phase and per study, so that sample and phase effects
  can be separated and a sample-level batch term can be used safely.
- Per-sample chemistry and cell/nucleus metadata as explicit covariates.

## References

- Marečková M, et al. An integrated single-cell reference atlas of the
  human endometrium. *Nature Genetics* (2024).
- Garcia-Alonso L, et al. Mapping the temporal and spatial dynamics of
  the human endometrium in vivo and in vitro. *Nature Genetics* (2021).
- Wang W, et al. Single-cell transcriptomic atlas of the human
  endometrium during the menstrual cycle. *Nature Medicine* (2020).
- Huang dataset: as included and cited in Marečková et al. (2024).
- Hao Y, et al. Dictionary learning for integrative, multimodal and
  scalable single-cell analysis (Seurat v5). *Nature Biotechnology*
  (2024).
- Korsunsky I, et al. Fast, sensitive and accurate integration of
  single-cell data with Harmony (Harmony and LISI). *Nature Methods*
  (2019).
- Germain PL, et al. Doublet identification in single-cell sequencing
  data using scDblFinder. *F1000Research* (2021).
- Andreatta M, Carmona SJ. UCell: robust and scalable single-cell gene
  signature scoring. *Computational and Structural Biotechnology
  Journal* (2021).
- Zappia L, Oshlack A. Clustering trees: a visualization for evaluating
  clusterings at multiple resolutions. *GigaScience* (2018).

# Session info

``` r
sessionInfo()
```

    ## R version 4.4.0 (2024-04-24)
    ## Platform: aarch64-apple-darwin20
    ## Running under: macOS 26.6.2
    ## 
    ## Matrix products: default
    ## BLAS:   /System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib 
    ## LAPACK: /Library/Frameworks/R.framework/Versions/4.4-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.0
    ## 
    ## locale:
    ## [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
    ## 
    ## time zone: Asia/Kolkata
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats4    stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ##  [1] future_1.67.0               clustree_0.5.1              ggraph_2.2.2                lisi_1.0                    harmony_1.2.4              
    ##  [6] Rcpp_1.1.1                  UCell_2.8.0                 scDblFinder_1.18.0          SingleCellExperiment_1.26.0 SummarizedExperiment_1.34.0
    ## [11] Biobase_2.64.0              GenomicRanges_1.56.2        GenomeInfoDb_1.40.1         IRanges_2.38.1              S4Vectors_0.42.1           
    ## [16] BiocGenerics_0.50.0         MatrixGenerics_1.16.0       matrixStats_1.5.0           patchwork_1.3.2             tibble_3.3.0               
    ## [21] readr_2.1.5                 tidyr_1.3.1                 dplyr_1.1.4                 ggplot2_3.5.2               Matrix_1.7-4               
    ## [26] Seurat_5.3.0                SeuratObject_5.2.0          sp_2.2-0                   
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] R.methodsS3_1.8.2         dichromat_2.0-0.1         vroom_1.6.5               goftest_1.2-3             Biostrings_2.72.1        
    ##   [6] vctrs_0.6.5               spatstat.random_3.4-1     digest_0.6.37             png_0.1-8                 shape_1.4.6.1            
    ##  [11] ggrepel_0.9.6             deldir_2.0-4              parallelly_1.45.1         MASS_7.3-65               reshape2_1.4.4           
    ##  [16] httpuv_1.6.16             foreach_1.5.2             qvalue_2.36.0             withr_3.0.2               xfun_0.53                
    ##  [21] ggfun_0.2.0               ggpubr_0.6.1              survival_3.8-3            memoise_2.0.1             ggbeeswarm_0.7.2         
    ##  [26] gson_0.1.0                clusterProfiler_4.12.6    systemfonts_1.2.3         tidytree_0.4.6            zoo_1.8-14               
    ##  [31] GlobalOptions_0.1.2       pbapply_1.7-4             R.oo_1.27.1               Formula_1.2-5             KEGGREST_1.44.1          
    ##  [36] promises_1.3.3            httr_1.4.7                rstatix_0.7.2             restfulr_0.0.16           globals_0.18.0           
    ##  [41] fitdistrplus_1.2-4        rstudioapi_0.17.1         UCSC.utils_1.0.0          miniUI_0.1.2              generics_0.1.4           
    ##  [46] DOSE_3.30.5               curl_7.0.0                zlibbioc_1.50.0           ScaledMatrix_1.12.0       polyclip_1.10-7          
    ##  [51] GenomeInfoDbData_1.2.12   SparseArray_1.4.8         xtable_1.8-4              stringr_1.5.2             doParallel_1.0.17        
    ##  [56] evaluate_1.0.5            S4Arrays_1.4.1            hms_1.1.3                 irlba_2.3.5.1             colorspace_2.1-1         
    ##  [61] ROCR_1.0-11               reticulate_1.43.0         spatstat.data_3.1-8       magrittr_2.0.3            lmtest_0.9-40            
    ##  [66] later_1.4.4               viridis_0.6.5             ggtree_3.12.0             lattice_0.22-7            spatstat.geom_3.5-0      
    ##  [71] future.apply_1.20.0       shadowtext_0.1.6          scattermore_1.2           XML_3.99-0.19             scuttle_1.14.0           
    ##  [76] cowplot_1.2.0             RcppAnnoy_0.0.22          pillar_1.11.0             nlme_3.1-168              iterators_1.0.14         
    ##  [81] compiler_4.4.0            beachmat_2.20.0           RSpectra_0.16-2           stringi_1.8.7             tensor_1.5.1             
    ##  [86] GenomicAlignments_1.40.0  plyr_1.8.9                crayon_1.5.3              abind_1.4-8               BiocIO_1.14.0            
    ##  [91] scater_1.32.1             gridGraphics_0.5-1        locfit_1.5-9.12           graphlayouts_1.2.2        org.Hs.eg.db_3.19.1      
    ##  [96] bit_4.6.0                 fastmatch_1.1-6           codetools_0.2-20          BiocSingular_1.20.0       bslib_0.9.0              
    ## [101] GetoptLong_1.0.5          plotly_4.11.0             mime_0.13                 splines_4.4.0             circlize_0.4.16          
    ## [106] fastDummies_1.7.5         sparseMatrixStats_1.16.0  knitr_1.50                blob_1.2.4                utf8_1.2.6               
    ## [111] clue_0.3-66               fs_1.6.6                  listenv_0.9.1             checkmate_2.3.3           DelayedMatrixStats_1.26.0
    ## [116] ggsignif_0.6.4            ggplotify_0.1.2           statmod_1.5.0             tzdb_0.5.0                tweenr_2.0.3             
    ## [121] pkgconfig_2.0.3           pheatmap_1.0.13           tools_4.4.0               cachem_1.1.0              RhpcBLASctl_0.23-42      
    ## [126] RSQLite_2.4.3             viridisLite_0.4.2         DBI_1.2.3                 fastmap_1.2.0             rmarkdown_2.29           
    ## [131] scales_1.4.0              grid_4.4.0                ica_1.0-3                 Rsamtools_2.20.0          broom_1.0.9              
    ## [136] sass_0.4.10               dotCall64_1.2             carData_3.0-5             RANN_2.6.2                farver_2.1.2             
    ## [141] scatterpie_0.2.5          tidygraph_1.3.1           yaml_2.3.10               rtracklayer_1.64.0        cli_3.6.5                
    ## [146] purrr_1.1.0               lifecycle_1.0.4           uwot_0.2.3                presto_1.0.0              bluster_1.14.0           
    ## [151] backports_1.5.0           BiocParallel_1.38.0       gtable_0.3.6              rjson_0.2.23              ggridges_0.5.7           
    ## [156] progressr_0.15.1          ape_5.8-1                 parallel_4.4.0            limma_3.60.6              jsonlite_2.0.0           
    ## [161] edgeR_4.2.2               RcppHNSW_0.6.0            bitops_1.0-9              bit64_4.6.0-1             xgboost_1.7.11.1         
    ## [166] Rtsne_0.17                yulab.utils_0.2.1         spatstat.utils_3.1-5      BiocNeighbors_1.22.0      formattable_0.2.1        
    ## [171] jquerylib_0.1.4           metapod_1.12.0            GOSemSim_2.30.2           dqrng_0.4.1               spatstat.univar_3.1-4    
    ## [176] R.utils_2.13.0            lazyeval_0.2.2            shiny_1.11.1              htmltools_0.5.8.1         enrichplot_1.24.4        
    ## [181] GO.db_3.19.1              sctransform_0.4.2         rappdirs_0.3.3            glue_1.8.0                spam_2.11-1              
    ## [186] httr2_1.2.1               XVector_0.44.0            RCurl_1.98-1.17           treeio_1.28.0             scran_1.32.0             
    ## [191] dittoSeq_1.16.0           gridExtra_2.3             igraph_2.1.4              R6_2.6.1                  ggiraph_0.9.0            
    ## [196] forcats_1.0.0             labeling_0.4.3            cluster_2.1.8.1           Scillus_0.5.0             aplot_0.2.8              
    ## [201] DelayedArray_0.30.1       tidyselect_1.2.1          vipor_0.4.7               ggforce_0.5.0             car_3.1-3                
    ## [206] AnnotationDbi_1.66.0      S7_0.2.0                  rsvd_1.0.5                KernSmooth_2.23-26        data.table_1.17.8        
    ## [211] htmlwidgets_1.6.4         fgsea_1.30.0              ComplexHeatmap_2.20.0     RColorBrewer_1.1-3        rlang_1.1.6              
    ## [216] spatstat.sparse_3.1-0     spatstat.explore_3.5-2    uuid_1.2-1                beeswarm_0.4.0
