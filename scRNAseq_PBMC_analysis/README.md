# scRNA-seq Analysis of 10x Genomics PBMC 3k

End-to-end Scanpy analysis of the 10x Genomics PBMC 3k dataset (2,700 peripheral blood mononuclear cells from a healthy donor). Built as a two-week self-directed training project.

This is a learning project, not novel research. The dataset, pipeline, and cell-type assignments are the field-standard PBMC 3k walkthrough; the value here is that I can run a complete scverse workflow end-to-end, explain every step in my own words, and reason about where the defaults would need adjusting for a real dataset.

**Author:** Abyan Hussain · MSc Bioinformatics, University of Edinburgh (graduating September 2026)

---

## Project summary

| Step | Tool / method |
|---|---|
| Load 10x data | `sc.datasets.pbmc3k()` → AnnData |
| Quality control | per-cell gene counts, total counts, % mitochondrial |
| Doublet detection | Scrublet (see note below) |
| Normalisation | per-cell normalisation to 10,000 + log1p |
| Feature selection | highly variable genes (Seurat flavour) |
| Covariate correction | regress out total counts + % mitochondrial |
| Dimensionality reduction | PCA (ARPACK, 40 PCs) |
| Embedding | UMAP |
| Clustering | Leiden (igraph flavor, resolution 0.9) |
| Marker genes | Wilcoxon rank-sum test per cluster |
| Manual annotation | canonical PBMC markers + dotplot |
| Automated annotation | CellTypist `Immune_All_Low.pkl` with majority voting |

---

## Key results (extracted from notebook outputs)

### Dataset dimensions

| Stage | Cells | Genes |
|---|---|---|
| Raw | 2,700 | 32,738 |
| After QC filtering | 2,638 | 13,714 |
| After HVG selection | 2,638 | 1,838 |

### Cell-type composition (manual annotation, 8 Leiden clusters)

| Cell type | n cells |
|---|---:|
| CD4 T | 1,136 |
| CD14+ Monocytes | 478 |
| B | 341 |
| CD8 T | 313 |
| NK | 163 |
| FCGR3A+ Monocytes | 158 |
| Dendritic | 36 |
| Megakaryocytes | 13 |

### Manual vs CellTypist agreement

CellTypist's `Immune_All_Low.pkl` model labelled every manually annotated cluster consistently within the correct major lineage — **100% agreement at the major-lineage level**:

| Manual label | CellTypist label | n cells |
|---|---|---:|
| CD4 T | Tcm/Naive helper T cells | 1,136 |
| CD14+ Mono | Classical monocytes | 478 |
| B | B cells | 341 |
| CD8 T | Tem/Trm cytotoxic T cells | 313 |
| NK | CD16+ NK cells | 163 |
| FCGR3A+ Mono | Non-classical monocytes | 158 |
| Dendritic | DC | 36 |
| Megakaryocyte | Megakaryocytes/platelets | 13 |

Full crosstab is in [results/manual_vs_celltypist_crosstab.csv](results/manual_vs_celltypist_crosstab.csv).

### Key marker genes confirming annotation

Top Wilcoxon markers for each cluster (top 20 per cluster in [results/marker_genes_per_cluster_top20.csv](results/marker_genes_per_cluster_top20.csv)):

| Cluster | Cell type | Top biological markers |
|---|---|---|
| 0 | CD4 T | `IL7R`, `LTB`, `CD3D` |
| 1 | B | `CD79A`, `MS4A1`, `HLA-DRA` |
| 2 | FCGR3A+ Mono | `LST1`, `FCER1G`, `FCGR3A` |
| 3 | NK | `GNLY`, `NKG7`, `GZMB` |
| 4 | CD8 T | `CCL5`, `NKG7`, `GZMA` |
| 5 | CD14+ Mono | `LYZ`, `S100A9`, `S100A8` |
| 6 | Dendritic | `FCER1A`, `HLA-DPA1` |
| 7 | Megakaryocyte | `PPBP`, `PF4`, `GNG11` |

---

## Figures

All figures saved to [figures/](figures/) at 150 dpi:

- `qc_violin.png` — per-cell QC metric distributions before filtering
- `pca_variance.png` — PCA variance elbow plot
- `umap_markers_preview.png` — UMAP with canonical markers (CST3, NKG7, PPBP)
- `umap_leiden.png` — UMAP coloured by Leiden cluster
- `rank_genes_groups.png` — top marker genes per cluster (Wilcoxon)
- `marker_dotplot.png` — canonical marker expression per cluster (core evidence figure)
- `umap_celltypes.png` — UMAP coloured by manual cell-type annotation
- `umap_celltypist.png` — UMAP coloured by CellTypist automated annotation
- `celltypist_comparison.png` — manual vs CellTypist cross-tabulation heatmap

---

## Repository structure

```
.
├── notebooks/
│   └── 01_pbmc3k_analysis.ipynb     # full analysis, outputs preserved
├── figures/                          # saved PNGs (150 dpi)
├── results/
│   ├── pbmc3k_processed.h5ad        # processed AnnData (HVG space)
│   ├── marker_genes_per_cluster_top20.csv
│   ├── manual_vs_celltypist_crosstab.csv
│   └── celltype_annotations.csv
├── data/                             # empty — dataset is downloaded at runtime
├── environment.yml
├── LICENSE
└── README.md
```

---

## Reproducibility

### 1. Clone and enter the repo

```bash
git clone <repo-url>
cd scRNAseq_PBMC_analysis
```

### 2. Create the conda environment

```bash
conda env create -f environment.yml
conda activate scrnaseq-pbmc3k
```

### 3. Run the notebook

```bash
jupyter lab notebooks/01_pbmc3k_analysis.ipynb
```

The 10x PBMC 3k dataset (~6 MB) is downloaded automatically on first run via `sc.datasets.pbmc3k()` and cached under `~/.cache/scanpy/`. The CellTypist `Immune_All_Low.pkl` model (~40 MB) is downloaded on first run and cached under `~/.celltypist/`.

Every random-seeded step uses `random_state=0`, so results are reproducible across runs within the same environment. Different Scanpy / leidenalg versions will produce slightly different cluster boundaries — see the note in §8 of the notebook about the `igraph` vs `leidenalg` flavor difference.

### Note on Scrublet

The notebook includes a Scrublet code block (§4) but skips execution on the platform I developed this on — Scrublet depends on `numba`, which requires LLVM binaries that were not available for compilation on my system. This has no effect on downstream results for PBMC 3k specifically (it is a clean, single-donor prep with a negligible doublet rate) but would matter on any larger or multi-lane dataset. The code to call Scrublet is present in the notebook as a comment, ready to run on a platform with working numba.

---

## What I learned

- **`adata.raw` is essential.** Forgetting to freeze the full log-normalised matrix before HVG subsetting means you can't plot non-HVG genes later. Easy to miss; annoying to recover from.
- **Leiden resolution is a feedback loop with annotation.** You pick the coarsest resolution at which every cluster maps cleanly to one cell type. Overclustering produces sub-clusters that look real in UMAP but dissolve under marker inspection.
- **Algorithm parameters are not stable across implementations.** Resolution 0.5 with the older `leidenalg` flavor gives 8 clusters on PBMC 3k; the same resolution with the newer `igraph` flavor gives 6. Reproducing published analyses means pinning implementations, not just parameters.
- **Automated annotators need sanity-checking.** CellTypist gave finer subtype labels than my 8-cluster partition, and major-lineage agreement was perfect here. On a noisier dataset — especially near the T/NK boundary — I would cross-check individual predictions against marker expression before trusting the output.
- **Wilcoxon is for cluster markers, not condition DE.** `rank_genes_groups` treats each cell as independent, which is fine for identifying cluster-specific genes (comparing across cell types). It is not valid for case vs control comparisons where cells from the same donor are pseudoreplicates — the right approach is pseudobulk aggregation + DESeq2/edgeR.

---

## What I would do next

1. **Real experimental comparison.** Run pseudobulk DE (decoupler-py + DESeq2) on a dataset with case/control or time-point structure. This is where scRNA-seq is actually most informative, and the pseudobulk step is the main gap between a tutorial walkthrough and a real analysis.
2. **Multi-sample integration.** Harmony or scVI on a batch-effect scenario to learn the practical tradeoffs between linear correction and deep-generative approaches.
3. **Trajectory inference.** PAGA on a developmental dataset (e.g. haematopoiesis) to work with data that has a biologically meaningful directionality.
4. **Ambient RNA correction.** SoupX or CellBender on a noisier dataset where ambient contamination is a real concern — PBMC 3k is too clean for this to matter.

---

## References

1. Wolf FA, Angerer P & Theis FJ (2018). SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology* 19:15. https://doi.org/10.1186/s13059-017-1382-0
2. Luecken MD & Theis FJ (2019). Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology* 15:e8746. https://doi.org/10.15252/msb.20188746
3. Heumos L, Schaar AC, Lance C et al. (2023). Best practices for single-cell analysis across modalities. *Nature Reviews Genetics* 24:550–572. https://doi.org/10.1038/s41576-023-00586-w
4. Domínguez Conde C et al. (2022). Cross-tissue immune cell analysis reveals tissue-specific features in humans. *Science* 376:eabl5197. https://doi.org/10.1126/science.abl5197
5. 10x Genomics PBMC 3k dataset. https://www.10xgenomics.com/resources/datasets/pbmc-from-a-healthy-donor-2-standard-1-1-0

---

## License

MIT — see [LICENSE](LICENSE).
