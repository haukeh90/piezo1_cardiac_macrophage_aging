# Loss of Macrophage Piezo1 Promotes Progressive Cardiac Dysfunction With Age

Analysis code for the main figures of Horstmann, Zehender et al., *Circulation Research* 2026
(doi [10.1161/CIRCRESAHA.126.328909](https://doi.org/10.1161/CIRCRESAHA.126.328909)): single-cell and
single-nucleus RNA-seq of murine hearts (wild type and myeloid Piezo1 knockout at 2, 6 and 12 months)
and PIEZO1 expression in human cardiac macrophages.

Data: raw and processed sequencing data are available from GEO as stated in the data availability
statement of the paper. The human cardiac single-cell resource and the external data sets are listed there
as well.

## Layout

```
code/
  01_object_generation/        QC and doublet removal per library, integration and annotation, myeloid subclustering
  02_differential_expression/  pseudobulk differential expression (Libra, edgeR-LRT) per comparison
  Figure_1/ Figure_2/ Figure_4/  one script per panel group
rerun/                         optional: re-executes the figure scripts on a copy of the inputs
```

Every script starts with a header (panels, input, output) and reads and writes relative to one project
folder:

```r
Sys.setenv(PIEZO_DIR = "/path/to/project")
```

Panels were either written by the script or drawn in GraphPad Prism from a table the script exports.
The shares of regulated genes in Fig. 1h, 2c and 4f were derived from the result tables of the differential
expression scripts.
Schematics, echocardiography, patch clamp, flow cytometry, imaging, qPCR and targeted RNA-seq (Fig. 3, 5c-g,
6a-d, 6g-h), the whole-ventricle proteome and the kinase profiling (Fig. 4b-c, 6e-f) and pathway enrichment
with Metascape are not part of this repository. Genes submitted to Metascape were taken from the result
tables of the differential expression scripts.

## Figure-to-code map

| Figure | Content | Script |
|---|---|---|
| 1a-b | QC, doublet removal, merge, Harmony integration, annotation | `01_object_generation/01_QC_doublet_removal.R`, `02_integration_annotation.R` |
| 1b-d | UMAP, marker heatmap, cell counts per library (stacked bars in Prism) | `Figure_1/Fig1BCD_UMAP_markers_composition.R` |
| 1e-g | SenMayo module score (UCell): UMAP, mean per cell type, ranked scores in myeloid cells (Prism) | `Figure_1/Fig1EFG_SenMayo_module.R` |
| 1h | Age effect in wild type per cell type, share of regulated genes (Prism) | `02_differential_expression/DE_age_WT_cells.R`, `DE_age_WT_nuclei.R` |
| 1i-j | Myeloid result table (genes higher at 2 or 12 months for Metascape) | `02_differential_expression/DE_age_WT_cells.R` |
| 2a-b | Myeloid subclustering, UMAP, marker dot plot | `01_object_generation/03_myeloid_subclustering.R`, `Figure_2/Fig2AB_myeloid_UMAP_marker_dotplot.R` |
| 2c | Age effect per myeloid subset, share of regulated genes (Prism) | `02_differential_expression/DE_age_WT_myeloid_subsets.R` |
| 2d-e | GSEA in TLF and MHCII macrophages | `Figure_2/Fig2DE_GSEA_TLF_MHCII.R` |
| 2f | Mechanosensitive ion channels per subset and age | `Figure_2/Fig2F_ion_channel_heatmaps.R` |
| 2g-h | Correlation of the SenMayo score with channel activity and Piezo1 | `Figure_2/Fig2GH_senescence_correlations.R` |
| 2j | PIEZO1 pseudobulk per donor in human cardiac macrophage subsets (Prism) | `Figure_2/Fig2J_human_PIEZO1_pseudobulk.R` |
| 4d-e | UMAP by genotype, cell counts per library (stacked bars in Prism) | `Figure_4/Fig4DE_UMAP_composition_KO_WT.R` |
| 4f | Piezo1-KO vs WT per cell type at 2 and 12 months, share of upregulated genes (Prism) | `02_differential_expression/DE_KO_vs_WT_2m_cells.R`, `_2m_nuclei.R`, `_12m_cells.R`, `_12m_nuclei.R` |
| 4g | Cardiomyocytes, Piezo1-KO vs WT at 12 months: result table (volcano in Prism, genes for Metascape) | `02_differential_expression/DE_KO_vs_WT_12m_nuclei.R` |
| 5a-b | Myeloid result tables at 2, 6 and 12 months (genes per genotype for Metascape: circos plot, pathway heatmap) | `02_differential_expression/DE_KO_vs_WT_2m_cells.R`, `_6m_cells.R`, `_12m_cells.R` |

## Rerun

```bash
SRC=/path/to/project RERUN=/path/to/rerun_check bash rerun/run_rerun.sh
```

copies the inputs of each step into `RERUN`, runs the scripts there and compares all tables and figure
files with the originals. Object generation is not part of the rerun; the pseudobulk steps are optional
(see the header of `run_rerun.sh`).

## Software

R 4.4, Seurat 5, harmony, DoubletFinder, Libra (neurorestore/Libra), edgeR, UCell, clusterProfiler,
org.Mm.eg.db; GraphPad Prism 10; Metascape.

The scripts were written for Seurat 5.0. Current SeuratObject versions no longer accept
`GetAssayData(slot = )`, which Libra and one script use (see the script headers). GO-based results depend on
the annotation version (published panels: org.Mm.eg.db 3.19.1).
