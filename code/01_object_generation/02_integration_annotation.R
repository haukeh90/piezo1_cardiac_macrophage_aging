# ==============================================================================
# Piezo1 | merge of all libraries, Harmony integration, clustering and annotation
#
# Panels : Fig. 1a-b (integrated object used throughout)
# Input  : QC/<library>/<library>.rds (01_QC_doublet_removal.R)
#          doublet_finder_parameters.csv (sample sheet; from this folder, placed in the project folder)
# Output : data/piezo_harmony.rds (columns ID, Group, sample, Age, seurat_clusters, global)
# Notes  : 46 libraries: single-cell (CD45+ leukocytes) and single-nucleus libraries at 2 and 12 months,
#          single-cell libraries at 6 months. ID = mouse (pseudonymised, M01-M27) and modality (_c cells, _n nuclei).
#          The merge is written as a loop over the sample sheet; integration, clustering and annotation as run.
# ==============================================================================
PIEZO_DIR <- Sys.getenv("PIEZO_DIR", unset = "~/piezo")

library(Seurat)
library(harmony)
library(dplyr)
library(ggplot2)
options(Seurat.object.assay.version = "v3")

#load the filtered libraries and add metadata------------------------------------
samples <- read.csv(file.path(PIEZO_DIR, "doublet_finder_parameters.csv"))
objects <- lapply(seq_len(nrow(samples)), function(i) {
  obj <- readRDS(file.path(PIEZO_DIR, "QC", samples$library[i], paste0(samples$library[i], ".rds")))
  obj$ID     <- samples$library[i]
  obj$Group  <- samples$Group[i]
  obj$sample <- samples$sample[i]
  obj$Age    <- samples$Age[i]
  obj[["SCT"]] <- NULL
  obj
})

#merge samples-------------------------------------------------------------------
piezo_harmony <- merge(objects[[1]], y = objects[-1], add.cell.ids = samples$library, project = "piezo_final")
rm(objects)

#normalisation, Harmony integration and clustering-------------------------------
#clean metadata of DoubletFinder Metrics
piezo_harmony@meta.data <- piezo_harmony@meta.data %>% select(-starts_with("DF"))
piezo_harmony@meta.data <- piezo_harmony@meta.data %>% select(-starts_with("pANN"))

DefaultAssay(piezo_harmony) <- "RNA"

piezo_harmony <- NormalizeData(piezo_harmony) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2500) %>%
  ScaleData() %>% RunPCA(verbose = FALSE)


#Run Harmony
piezo_harmony <- RunHarmony(piezo_harmony, group.by.vars = "ID")
piezo_harmony <- RunUMAP(piezo_harmony, reduction = "harmony", dims = 1:30, n.neighbors = 30, metric = "euclidean")
piezo_harmony <- FindNeighbors(piezo_harmony, reduction = "harmony", dims = 1:30, k.param = 30) %>%
  FindClusters(resolution = 0.8, algorithm = 1) #check wheter default resolution is 0.8
DimPlot(piezo_harmony, label = T)


#annotation of the major cardiac cell populations--------------------------------
Idents(piezo_harmony) <- "seurat_clusters"
DimPlot(piezo_harmony, group.by = "seurat_clusters", reduction = "umap", label = T, repel = T)
piezo_harmony <- RenameIdents(piezo_harmony,
                              `0` = "Cardiomyocytes",
                              `1` = "Fibroblasts",
                              `2` = "Endothelial",
                              `3` = "Myeloid",
                              `4` = "Cardiomyocytes",
                              `5` = "B_cells",
                              `6` = "Myeloid",
                              `7` = "Myeloid",
                              `8` = "Pericytes",
                              `9` = "NK_T",
                              `10` = "Myeloid",
                              `11` = "Endothelial",
                              `12` = "Fibroblasts",
                              `13` = "Cardiomyocytes",
                              `14` = "NK_T",
                              `15` = "Myeloid",
                              `16` = "Myeloid",
                              `17` = "Endothelial",
                              `18` = "SMCs",
                              `19` = "Fibroblasts",
                              `20` = "Lymphatic_Endothelial",
                              `21` = "Myeloid",
                              `22` = "Cardiomyocytes",
                              `23` = "Fibroblasts",
                              `24` = "Myeloid",
                              `25` = "Cardiomyocytes",
                              `26` = "SMCs",
                              `27` = "Fibroblasts",
                              `28` = "Cardiomyocytes",
                              `29` = "Neuronal",
                              `30` = "Cardiomyocytes",
                              `31` = "Cardiomyocytes",
                              `32` = "Myeloid",
                              `33` = "SMCs",
                              `34` = "Adipocyte",
                              `35` = "Mesothelial",
                              `36` = "Cardiomyocytes"
)

DimPlot(piezo_harmony, reduction = "umap", label = T, repel = T, raster = F)

piezo_harmony[["global"]] <- Idents(object = piezo_harmony)
levels(piezo_harmony)
DimPlot(piezo_harmony,
        group.by = "global",
        reduction = "umap",
        label = T, pt.size = 0.5, repel = T, raster = F)


saveRDS(piezo_harmony, file.path(PIEZO_DIR, "data/piezo_harmony.rds"))
