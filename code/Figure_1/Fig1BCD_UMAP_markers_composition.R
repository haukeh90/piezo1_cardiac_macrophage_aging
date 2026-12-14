# ==============================================================================
# Piezo1 | global UMAP, marker heatmap and cell type composition (wild type)
#
# Panels : Fig. 1b (UMAP), 1c (marker heatmap), 1d (stacked bars; drawn in Prism from the count tables)
# Input  : data/piezo_harmony.rds (integrated object, see 01_object_generation)
# Output : Figures/Fig1/plots/umap_wt.pdf, heatmap_top10.jpg
#          Figures/Fig1/tables/cluster_abundance_cells.xlsx, cluster_abundance_nuclei.xlsx, cluster_markers.xlsx
# Notes  : Composition is evaluated within each modality: immune populations in the single-cell libraries,
#          all other populations in the single-nucleus libraries.
# ==============================================================================
PIEZO_DIR <- Sys.getenv("PIEZO_DIR", unset = "~/piezo")

library(Seurat)
library(SeuratData)
library(ggplot2)
library(data.table)
library(dplyr)
library(pheatmap)
library(readr)
library(Nebulosa)

setwd(file.path(PIEZO_DIR, "Figures/Fig1"))
set.seed(123)

#Export UMAP for Fig1 ----------------------------------------------------------

#read in object
piezo_harmony <- readRDS(file.path(PIEZO_DIR, "data/piezo_harmony.rds"))

#subset on WT only
Idents(piezo_harmony) <- "Group"
piezo_WT <- subset(piezo_harmony, idents = "WT")

#Export UMAP
cols = c(`Endothelial` = "#BC3C29",
         `Fibroblasts` = "#E7D294",
         `Cardiomyocytes` = "#458EAB",
         `Myeloid` = "#445E82",
         `Pericytes` = "#85AC6C",
         `SMCs` = "#60959B",
         `Lymphatic_Endothelial` = "#EC518C",
         `Mast` = "#E47645",
         `B_cells` = "#A0522D",  # Sienna
         `NK_T` = "#20B2AA",     # LightSeaGreen
         `Neuronal` = "#FF4500",  # SaddleBrown
         `Adipocyte` = "#556B2F",  # DarkOliveGreen
         `Mesothelial` = "#9932CC"  # DarkOrchid
)

DimPlot(piezo_WT, group.by = "global", raster = F, cols = cols) & NoLegend() & NoAxes() & labs(title = NULL)
ggsave("plots/umap_wt.jpg", units = "cm", height = 16, width = 18)
ggsave("plots/umap_wt.pdf", units = "cm", height = 16, width = 18)
DimPlot(piezo_WT, group.by = "global", raster = F, cols = cols, label = T, repel = T) & NoAxes() & labs(title = NULL)
ggsave("plots/umap_wt_w_legend.jpg", units = "cm", height = 16, width = 18)

#rename for abundance
#one identifier per mouse: library ID without the modality suffix (_c cells, _n nuclei)
piezo_WT$replicates <- sub("_[cn]$", "", piezo_WT$ID)

#export abundance
piezo_WT$Age.ID <- paste(piezo_WT$Age, piezo_WT$replicates, sep = "_")
md <- piezo_WT@meta.data %>% as.data.table
head(md)
cluster_abundance <- md[, .N, by = c("Age.ID", "global")] %>%
  dcast(., Age.ID ~ global, value.var = "N")
openxlsx::write.xlsx(cluster_abundance,
                     "tables/cluster_abundance.xlsx", asTable =F, rowNames =T)

#Export abundance for cells and nuclei seperately
Idents(piezo_WT) <- "sample"
piezo_WT_cells <- subset(piezo_WT, idents = "cells")
Idents(piezo_WT_cells) <- "global"
levels(piezo_WT_cells)
piezo_WT_cells <- subset(piezo_WT_cells, idents = c("Myeloid", "NK_T", "B_cells"))
piezo_WT_cells$Age.ID <- paste(piezo_WT_cells$Age, piezo_WT_cells$replicates, sep = "_")
md <- piezo_WT_cells@meta.data %>% as.data.table
head(md)
cluster_abundance_cells <- md[, .N, by = c("Age.ID", "global")] %>%
  dcast(., Age.ID ~ global, value.var = "N")
openxlsx::write.xlsx(cluster_abundance_cells,
                     "tables/cluster_abundance_cells.xlsx", asTable =F, rowNames =T)

#Export abundance for nuclei and nuclei seperately
Idents(piezo_WT) <- "sample"
piezo_WT_nuclei <- subset(piezo_WT, idents = "nuclei")
Idents(piezo_WT_nuclei) <- "global"
levels(piezo_WT_nuclei)
piezo_WT_nuclei <- subset(piezo_WT_nuclei, idents = c("Myeloid", "NK_T", "B_cells"), invert = T)
piezo_WT_nuclei$Age.ID <- paste(piezo_WT_nuclei$Age, piezo_WT_nuclei$replicates, sep = "_")
md <- piezo_WT_nuclei@meta.data %>% as.data.table
head(md)
cluster_abundance_nuclei <- md[, .N, by = c("Age.ID", "global")] %>%
  dcast(., Age.ID ~ global, value.var = "N")
openxlsx::write.xlsx(cluster_abundance_nuclei,
                     "tables/cluster_abundance_nuclei.xlsx", asTable =F, rowNames =T)

#Doe Heatmap-------------------------------------------------------------------

#Hetamap
Idents(piezo_WT) <- "global"
cluster_markers <- FindAllMarkers(piezo_WT, only.pos = T, min.pct = 0.2, logfc.threshold = 0.25)
cluster_markers <- subset(cluster_markers, !grepl("^Gm", gene))
cluster_markers <- subset(cluster_markers, !grepl("^A33", gene))
cluster_markers <- subset(cluster_markers, !grepl("^A73", gene))
cluster_markers <- subset(cluster_markers, !grepl("^D83", gene))
cluster_markers <- subset(cluster_markers, !grepl("^493", gene))
cluster_markers <- subset(cluster_markers, !grepl("^BC0", gene))

significant_cluster_markers <- subset(cluster_markers, p_val_adj < 0.05)
significant_cluster_markers %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC) -> top10
duplicated_genes_list <- top10$gene[duplicated(top10$gene)]
print(duplicated_genes_list)
unique_genes_mask <- !duplicated(top10$gene)
unique_top10 <- top10[unique_genes_mask, ]
unique_top10 %>%
  group_by(cluster) %>%
  top_n(n = 3, wt = avg_log2FC) -> top3

cluster_averages <- AverageExpression(object = piezo_WT,
                                      assay="RNA",
                                      return.seurat = T,
                                      group.by ='global',
                                      features = top10$gene)
cols = c(`Endothelial` = "#BC3C29",
         `Fibroblasts` = "#E7D294",
         `Cardiomyocytes` = "#458EAB",
         `Myeloid` = "#445E82",
         `Pericytes` = "#85AC6C",
         `SMCs` = "#60959B",
         `Lymphatic_Endothelial` = "#EC518C",
         `Mast` = "#E47645",
         `B_cells` = "#A0522D",  # Sienna
         `NK_T` = "#20B2AA",     # LightSeaGreen
         `Neuronal` = "#FF4500",  # SaddleBrown
         `Adipocyte` = "#556B2F",  # DarkOliveGreen
         `Mesothelial` = "#9932CC"  # DarkOrchid
)
DoHeatmap(cluster_averages,  features = top10$gene, size=2, angle=0, raster=F, assay="RNA",
          slot="scale.data", draw.lines=F, label=F, lines.width=1, disp.min = -2, disp.max = 2, group.colors = cols) & NoLegend() &
  scale_fill_viridis_c(option = "inferno")
ggsave("plots/heatmap_top10.jpg", units = "cm", height = 18, width = 16)

DoHeatmap(cluster_averages,  features = top10$gene, size=2, angle=0, raster=F, assay="RNA",
          slot="scale.data", draw.lines=F, label=T, lines.width=1, disp.min = -2, disp.max = 2, group.colors = cols) &
  scale_fill_viridis_c(option = "inferno")
ggsave("plots/heatmap_top10_w_legend.jpg", units = "cm", height = 32, width = 16)

openxlsx::write.xlsx(cluster_markers, asTable = T,
                     "tables/cluster_markers.xlsx")
