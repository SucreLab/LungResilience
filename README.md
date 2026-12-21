# Code to generate the figures in: Alveolar mesenchyme maintains a BMP signaling gradient that confers resilience after neonatal lung injury

This repository contains the R code needed to reproduce the single-cell RNA sequencing (scRNA-seq) analysis and figures in the manuscript:

**Alveolar mesenchyme maintains a BMP signaling gradient that confers resilience after neonatal lung injury**

Nicholas M. Negretti, Taiana J. James, Shawyon P. Shirazi, Yeongseo Son, Imani Douglas, Arline Pierre-Louis, Shriya Garg, Christopher S. Jetter, Ruth Brown, Morgan Banks, Alexandria L. Sharkey, Gabriel Haire, Claire Bunn, Peter Gulleman, Bryan Millis, Evan Krystofiak, Meaghan A. Ransom, Miguel de Jesus, Annika Vannan, Saahithi Mallapragada, Gail Deutsch, Anne Hilgendorff, Nicholas E. Banovich, Christopher V. E. Wright, Jonathan A. Kropski, Jennifer M. S. Sucre

*[bioRxiv]* ([2026]); doi: pending

Raw and processed sequencing data are available on NCBI GEO under accession **[pending]**.
An interactive data explorer can be found at: **[pending]** *(https://lungcells.app.vumc.org/)*.

-----

## Software Environment

**R version 4.3.3** with **Seurat v4.4.0** was used to run the primary analysis pipeline. The software environment details are provided in [`./environment_info/`](./environment_info/):

- [`environment_info/environment.yml`](./environment_info/environment.yml) — Full Conda environment export (`r_lps_s4`, without platform build strings)
- [`environment_info/packages_core.txt`](./environment_info/packages_core.txt) — Minimal core package specification
- [`environment_info/r_packages.csv`](./environment_info/r_packages.csv) — Complete list of installed R packages and versions
- [`environment_info/r_session_info.txt`](./environment_info/r_session_info.txt) — `sessionInfo()` output with core libraries loaded

To recreate the Conda environment:

```bash
conda env create -f environment_info/environment.yml
conda activate r_lps_s4
```

*Note: Scripts using `CellChat` (`6_merged_figures/6_cellchat_analysis.rmd`, `7_cellchat_figures.rmd`, `7a_cellchat_sender_reciever.rmd`) require installing `CellChat` (and `khroma` for `7a_cellchat_sender_reciever.rmd`) if not already present in the base Conda environment.*

All R Markdown scripts resolve paths relative to the repository root (or the `BASE_WORKDIR` environment variable, if set). Place input datasets under `./data/` before running.

-----

## Analysis Pipeline

#### [1. Data Loading, Ambient RNA Removal & Normalization](./1_load_and_transform/)
Loads 10x Cell Ranger count matrices across postnatal timepoints (P5, P7, P14) and conditions (Non-injured / Control, LPS, LPS+Hyperoxia), removes ambient RNA with `SoupX`, demultiplexes sample hashing antibodies (`HTODemux`), normalizes with `SCTransform`, assigns major lung lineages, and re-normalizes each lineage separately.

#### [2. Epithelium](./2_epithelial/)
Doublet removal, cell type annotation, marker dotplots, proportion plots, and differential expression for the lung epithelium.

#### [3. Endothelium](./3_endothelial/)
Doublet removal, cell type annotation, marker dotplots, proportion plots, and differential expression for the lung endothelium.

#### [4. Mesenchyme](./4_mesenchymal/)
Doublet removal, cell type annotation, marker dotplots, proportion plots, and differential expression for the lung mesenchyme.

#### [5. Merge Annotated Lineages](./5_split_and_merge/)
Combines the annotated epithelial, endothelial, and mesenchymal objects across all conditions and timepoints, runs joint `SCTransform` / PCA / UMAP, and exports per-timepoint objects and `.h5ad` files.

#### [6. Merged Figures & CellChat](./6_merged_figures/)
Combined UMAPs, QC plots, lineage cell-type proportions, ECM/basement membrane and BMP pathway visualizations, differential expression strip plots (cell-level and mouse-level pseudobulk), `CellChat` intercellular signaling inference and visualizations, and targeted violin plots.

#### [7. Hashing Antibody QC & Per-Mouse Analysis](./7_hashing_ab/)
Hashtag oligo (HTO) assignment QC, biological replicate representation across cell types and clusters, and per-mouse gene expression validation.

#### [8. Human Neonatal Lung Injury Comparison](./8_human_data_comparison/)
Targeted expression comparison in human neonatal lung injury / bronchopulmonary dysplasia (BPD) scRNA-seq data.

#### [Helper Functions](./helper_functions/)
Shared utility functions, plotting themes, color palettes, and library imports sourced across the analysis scripts.
