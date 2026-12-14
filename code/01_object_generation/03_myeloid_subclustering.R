# ==============================================================================
# Piezo1 | subclustering and annotation of myeloid cells
#
# Panels : Fig. 2a (object used for all myeloid subset analyses)
# Input  : data/Myeloid_final.rds: the integrated heart object of 02_integration_annotation.R,
#          stored under this name at the time of the analysis
# Output : final_macrophage_reclustering/data/Myeloid_final.rds (13 annotated myeloid subsets, column 'annotation')
# Notes  : Myeloid cells of the single-cell libraries; Seurat v5 layers split by library, Harmony integration.
#          First round: resolution 1, removal of clusters without myeloid identity (18, 26, 27, 31).
#          Second round: resolution 0.5; cluster 6 (mixed transcriptome) removed before annotation.
# ==============================================================================
PIEZO_DIR <- Sys.getenv("PIEZO_DIR", unset = "~/piezo")

#Myeloid reclustering-----------------------------------------------------------
library(Seurat)
library(SeuratWrappers)
library(ggplot2)
library(patchwork)
options(future.globals.maxSize = 16 * 1024^3)
set.seed(123)
options(Seurat.Macrophageect.assay.version = "v5")

setwd(file.path(PIEZO_DIR, "final_macrophage_reclustering"))

#load object
Myeloid_final <- readRDS(file.path(PIEZO_DIR, "data/Myeloid_final.rds"))
DimPlot(Myeloid_final, reduction = "umap", group.by = "global")

#subset on Myelood and on cells
Idents(Myeloid_final) <- "global"
Myeloid <- subset(Myeloid_final, idents = "Myeloid")
Idents(Myeloid) <- "sample"
Myeloid <- subset(Myeloid, idents = "cells")
unique(Myeloid$sample)

#add assay
Myeloid[["RNA5"]] <- as(object = Myeloid[["RNA"]], Class = "Assay5")
DefaultAssay(Myeloid) <- "RNA5"
Myeloid[["RNA"]] <- NULL
rm(Myeloid_final)

#standard WF for unintegrated samples
Myeloid[["RNA5"]] <- split(Myeloid[["RNA5"]], f = Myeloid$ID)
Myeloid <- NormalizeData(Myeloid)
Myeloid <- FindVariableFeatures(Myeloid)
Myeloid <- ScaleData(Myeloid)
Myeloid <- RunPCA(Myeloid)
Myeloid <- FindNeighbors(Myeloid, dims = 1:30, reduction = "pca")
Myeloid <- FindClusters(Myeloid, resolution = 1, cluster.name = "unintegrated_clusters")
Myeloid <- RunUMAP(Myeloid, dims = 1:30, reduction = "pca", reduction.name = "umap.unintegrated")
DimPlot(Myeloid, reduction = "umap.unintegrated", group.by = c("unintegrated_clusters","Age", "Group"))
ggsave("plots/unintegrated_clusters.pdf", units = "cm", height = 12, width = 48)

#Integrate using Harmony
Myeloid <- IntegrateLayers(
  object = Myeloid, method = HarmonyIntegration,
  orig.reduction = "pca", new.reduction = "harmony",
  verbose = T
)
Myeloid <- FindNeighbors(Myeloid, reduction = "harmony", dims = 1:30)
Myeloid <- FindClusters(Myeloid, resolution = 1, cluster.name = "harmony_clusters")
Myeloid <- RunUMAP(Myeloid, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")
DimPlot(Myeloid, reduction = "umap.harmony", group.by = c("harmony_clusters", "Age", "Group"))
ggsave("plots/harmony_integrated_clusters.pdf", units = "cm", height = 12, width = 48)


#Remove clusters that have a Non-Myeloid Identity-------------------------------
DefaultAssay(Myeloid) <- "RNA5"
Myeloid[["RNA"]] <- NULL
Idents(Myeloid) <- "harmony_clusters"
levels(Myeloid)
Myeloid <- subset(Myeloid, idents = c("18", "26", "27", "31"), invert = T)
DimPlot(Myeloid, group.by = "harmony_clusters", label = T, reduction = "umap.harmony", repel = T)

#standard WF for unintegrated samples
Myeloid[["RNA5"]] <- split(Myeloid[["RNA5"]], f = Myeloid$ID)
Myeloid <- NormalizeData(Myeloid)
Myeloid <- FindVariableFeatures(Myeloid)
Myeloid <- ScaleData(Myeloid)
Myeloid <- RunPCA(Myeloid)

#Integrate using Harmony
Myeloid <- IntegrateLayers(
  object = Myeloid, method = HarmonyIntegration,
  orig.reduction = "pca", new.reduction = "harmony",
  verbose = T
)
Myeloid <- FindNeighbors(Myeloid, reduction = "harmony", dims = 1:30)
Myeloid <- FindClusters(Myeloid, resolution = 0.5, cluster.name = "harmony_clusters")
Myeloid <- RunUMAP(Myeloid, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")
DimPlot(Myeloid, reduction = "umap.harmony", group.by = c("harmony_clusters", "Age", "Group"))
ggsave("plots/harmony_integrated_clusters_cleaned.pdf", units = "cm", height = 12, width = 48)
DimPlot(Myeloid, reduction = "umap.harmony", group.by = c("harmony_clusters"), label = T, repel = T)
ggsave("plots/harmony_integrated_clusters_cleaned.pdf", units = "cm", height = 22, width = 32)

#Join Layers of RNA assay
Myeloid <- JoinLayers(Myeloid)

#save before ranming clusters------------------------------------------------
saveRDS(Myeloid,
        "data/Myeloid_final.rds")

#Rename Clusters for Res1------------------------------------------------------

#load object
Myeloid_final <- readRDS(file.path(PIEZO_DIR, "final_macrophage_reclustering/data/Myeloid_final.rds"))

Idents(Myeloid_final) <- "harmony_clusters"
Myeloid_final <- RenameIdents(Myeloid_final,
                              `0` = "Macrophage",
                              `1` = "Macrophage",
                              `2` = "Macrophage",
                              `3` = "Macrophage",
                              `4` = "Mono",
                              `5` = "Mono",
                              `6` = "Macrophage",
                              `7` = "Proliferating",
                              `8` = "Neutrophil",
                              `9` = "DC",
                              `10` = "Neutrophil",
                              `11` = "DC",
                              `12` = "Macrophage",
                              `13` = "Macrophage",
                              `14` = "Mono",
                              `15` = "Macrophage",
                              `16` = "Macrophage",
                              `17` = "Macrophage",
                              `18` = "DC",
                              `19` = "DC"

)
Myeloid_final[["annotation_low"]] <- Idents(object = Myeloid_final)
DimPlot(Myeloid_final, reduction = "umap.harmony", group.by = c("annotation_low"), label = T, repel = T)

#Remove cluster 6 from object (hyberid transcriptome?)--------------------------
Idents(Myeloid_final) <- "harmony_clusters"
Myeloid_final <- subset(Myeloid_final, idents = "6", invert = T)

#Rename Clusters for Res2------------------------------------------------------

Idents(Myeloid_final) <- "harmony_clusters"
levels(Myeloid_final)
DimPlot(Myeloid_final, label = T, repel = T, reduction = "umap.harmony")
Myeloid_final <- RenameIdents(Myeloid_final,
                              `0` = "MHCII_IL1B",
                              `1` = "TLF",
                              `2` = "MHCII",
                              `3` = "TLF",
                              `4` = "Ly6c_low",
                              `5` = "Ly6c_high",
                              `7` = "Proliferating",
                              `8` = "Neutrophil",
                              `9` = "cDC2",
                              `10` = "Neutrophil",
                              `11` = "cDC1",
                              `12` = "MHCII",
                              `13` = "MHCII_IL1B",
                              `14` = "Ly6c_low",
                              `15` = "TLF",
                              `16` = "Trem2_Spp1",
                              `17` = "Isg15",
                              `18` = "ASDC",
                              `19` = "Mature_cDC2"

)
Myeloid_final[["annotation"]] <- Idents(object = Myeloid_final)
DimPlot(Myeloid_final, reduction = "umap.harmony", group.by = c("annotation"), label = T, repel = T)

#save after ranming clusters----------------------------------------------------
saveRDS(Myeloid_final,
        "data/Myeloid_final.rds")
