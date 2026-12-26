# Etiology-Stratified Single-Cell Analysis of Calcium Homeostasis in Chronic Pancreatitis

Reproducible R analysis code and donor-level source tables supporting the manuscript:

> **Etiology-Stratified Single-Cell Analysis Reveals Divergent Calcium Signaling Trends in Pancreatic Monocytes of Idiopathic Versus Hereditary Chronic Pancreatitis**  
> Guowei Yang, Liming Song, Yang Liu, Make Liang, Xibin Duan*  
> *Department of Hepatobiliary and Pancreatic Surgery, Zhengzhou Central Hospital Affiliated to Zhengzhou University, Zhengzhou, Henan, China*

---

## Data Sources (Publicly Available on NCBI GEO)

Raw sequencing files are not redistributed here and should be downloaded directly from NCBI GEO:

- **GSE165045** (Primary cohort): Human pancreatic immune cell scRNA-seq (12 donors: 3 organ-donor controls, 5 hereditary CP, 4 idiopathic CP; 12 `*_filtered_feature_bc_matrix.h5` + Series Matrix).  
  https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165045
- **GSE326582** (External directional cohort): Human peripancreatic adipose tissue bulk RNA-seq (5 controls, 7 CP; `GSE326582_gene_fpkm.txt.gz` + Series Matrix).  
  https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE326582

---

## Repository Structure

```text
├── README.md                          # Overview & reproduction instructions
├── LICENSE                            # MIT License
├── calcium_config.R                   # 31-gene calcium homeostasis signature
├── palettes_topjournal.R              # Publication color palettes
├── scripts/
│   ├── 01_repro_scrna_core.R          # QC, Harmony, Monaco annotation, AddModuleScore, donor-level stats
│   ├── 01b_repro_mono_and_robustness.R# Monocyte pseudobulk DESeq2, KEGG GSEA, 2,000-UMI downsampling, 1,000 permutations
│   ├── 02_repro_cellchat_full.R       # Full-dataset CellChat v2 (32,005 cells, no subsampling)
│   ├── 03_repro_external_GSE326582.R  # External cohort GSE326582 scoring & limma DE
│   ├── 04_upgrade_figs_and_supptables.R # Donor-level 1,000-set null histogram & Supplementary Tables S1–S6
│   └── 05_build_composite_figs.R      # Publication composite figures (Figure 4 & Figure S1)
├── supplementary_tables/              # Supplementary Tables S1–S6 (CSV)
└── session_info/                      # Exact R 4.6.1 / Bioconductor 3.23 package manifests
```

---

## Software Environment

All analyses were reproduced in **R 4.6.1** with **Bioconductor 3.23** (`set.seed(42)`):
- `Seurat` (5.5.1), `SeuratObject` (5.4.0), `harmony` (2.0.5), `hdf5r` (1.3.16)
- `SingleR` (2.14.2), `celldex` (1.22.0), `SingleCellExperiment` (1.34.0)
- `DESeq2` (1.52.0), `clusterProfiler` (4.20.3), `org.Hs.eg.db` (3.23.1), `limma` (3.68.5)
- `CellChat` (2.2.0.9001), `GEOquery` (2.80.1), `ggplot2`, `patchwork`, `ggrepel`

Full `sessionInfo()` logs are archived in `session_info/`.

---

## Reproduction Order

Update `base_proj` at the top of each script to your local project directory containing downloaded GEO data, then run in order:

```bash
Rscript scripts/01_repro_scrna_core.R
Rscript scripts/02_repro_cellchat_full.R
Rscript scripts/03_repro_external_GSE326582.R
Rscript scripts/04_upgrade_figs_and_supptables.R
Rscript scripts/05_build_composite_figs.R
```

## License

This code is released under the MIT License (see `LICENSE`).
