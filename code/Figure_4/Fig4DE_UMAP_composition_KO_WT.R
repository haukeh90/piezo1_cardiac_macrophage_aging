# ==============================================================================
# Piezo1 | UMAP by genotype and cell type composition (Piezo1-KO vs WT)
#
# Panels : Fig. 4d (UMAPs), 4e (stacked bars; drawn in Prism from the count tables)
# Input  : data/piezo_harmony.rds
# Output : Figures/Fig4/plots/KO_global.pdf, WT_global.pdf
#          Figures/Fig4/tables/cluster_abundance_cells.xlsx, cluster_abundance_nuclei.xlsx
# ==============================================================================
PIEZO_DIR <- Sys.getenv("PIEZO_DIR", unset = "~/piezo")

library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
options(future.globals.maxSize = 16 * 1024^3)
options(Seurat.Macrophageect.assay.version = "v5")

setwd(file.path(PIEZO_DIR, "Figures/Fig4"))

#UMAPS for Figure--------------------------------------------------------------

piezo_harmony <- readRDS(file.path(PIEZO_DIR, "data/piezo_harmony.rds"))
Idents(piezo_harmony) <- "Group"
KO <- subset(piezo_harmony, idents = "KO")
DimPlot(KO, reduction = "umap", group.by = c("Group"), label = F, cols = "darkred",
        raster = F) & NoLegend() & NoAxes() & labs(title = NULL)
ggsave("plots/KO_global.pdf", units = "cm", height = 22, width = 26)

WT <- subset(piezo_harmony, idents = "WT")
DimPlot(WT, reduction = "umap", group.by = c("Group"), label = F, cols = "lightsteelblue",
        raster = F) & NoLegend() & NoAxes() & labs(title = NULL)
ggsave("plots/WT_global.pdf", units = "cm", height = 22, width = 26)


#export abundance for KO and WT for alle Timepoints ---------------------------
library(data.table)

#load object
piezo_harmony <- readRDS(file.path(PIEZO_DIR, "data/piezo_harmony.rds"))

#Export abundance for cells and nuclei seperately
Idents(piezo_harmony) <- "sample"
piezo_harmony_cells <- subset(piezo_harmony, idents = "cells")
Idents(piezo_harmony_cells) <- "global"
levels(piezo_harmony_cells)
piezo_harmony_cells <- subset(piezo_harmony_cells, idents = c("Myeloid", "NK_T", "B_cells"))
piezo_harmony_cells$Age.ID <- paste(piezo_harmony_cells$Age, piezo_harmony_cells$ID, sep = "_")
md <- piezo_harmony_cells@meta.data %>% as.data.table
head(md)
cluster_abundance_cells <- md[, .N, by = c("Age.ID", "global")] %>%
  dcast(., Age.ID ~ global, value.var = "N")
openxlsx::write.xlsx(cluster_abundance_cells,
                     "tables/cluster_abundance_cells.xlsx", asTable =F, rowNames =T)

#Export abundance for nuclei and nuclei seperately
Idents(piezo_harmony) <- "sample"
piezo_harmony_nuclei <- subset(piezo_harmony, idents = "nuclei")
Idents(piezo_harmony_nuclei) <- "global"
levels(piezo_harmony_nuclei)
piezo_harmony_nuclei <- subset(piezo_harmony_nuclei, idents = c("Myeloid", "NK_T", "B_cells"), invert = T)
piezo_harmony_nuclei$Age.ID <- paste(piezo_harmony_nuclei$Age, piezo_harmony_nuclei$ID, sep = "_")
md <- piezo_harmony_nuclei@meta.data %>% as.data.table
head(md)
cluster_abundance_nuclei <- md[, .N, by = c("Age.ID", "global")] %>%
  dcast(., Age.ID ~ global, value.var = "N")
openxlsx::write.xlsx(cluster_abundance_nuclei,
                     "tables/cluster_abundance_nuclei.xlsx", asTable =F, rowNames =T)
