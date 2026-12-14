# ==============================================================================
# Piezo1 | quality control and doublet removal per library
#
# Panels : Fig. 1a (workflow); preprocessing of all sc/snRNA-seq libraries
# Input  : cellranger/<library>/filtered_feature_bc_matrix (Cell Ranger output, see GEO)
#          doublet_finder_parameters.csv (expected doublet rate and pK per library; from this folder, placed in the project folder)
# Output : QC/<library>/<library>.rds (filtered singlets) and QC plots
# Notes  : Each library was processed with its own copy of this script; the copies differ only in the library,
#          the expected doublet rate and the pK read from the BCmetric plot. Both values are listed in
#          doublet_finder_parameters.csv. Filters: 200 < nFeature_RNA < 4000, percent.mt < 5.
#          DoubletFinder version with doubletFinder_v3 / paramSweep_v3.
# ==============================================================================
PIEZO_DIR <- Sys.getenv("PIEZO_DIR", unset = "~/piezo")

library(dplyr)
library(Seurat)
library(ggplot2)
library(DoubletFinder)

## Library and parameters ------------------------------------------------------------------------------
library_id <- "M09_n"   # one library at a time, see doublet_finder_parameters.csv
params <- read.csv(file.path(PIEZO_DIR, "doublet_finder_parameters.csv"))
par <- params[params$library == library_id, ]
out_dir <- file.path(PIEZO_DIR, "QC", library_id); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## General QC ---------------------------------------------------------------------------------------
data_dir <- file.path(PIEZO_DIR, "cellranger", library_id, "filtered_feature_bc_matrix")
list.files(data_dir) # Should show barcodes.tsv, genes.tsv, and matrix.mtx
expression_matrix <- Read10X(data.dir = data_dir)
obj<- CreateSeuratObject(counts = expression_matrix)
obj
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^mt")
VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
plot1 <- FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2
ggsave(file.path(out_dir, paste0("QC_", library_id, "_1.pdf")), width = 35, height = 12, units = "cm")
stat_QC <- c(mean(obj@meta.data$nFeature_RNA),mean(obj@meta.data$nCount_RNA),mean(obj@meta.data$percent.mt))
name <- c('nFeature_RNA', 'nCount_RNA', 'percent_MT')
dataframe.obj<- data.frame(name, stat_QC)
VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
ggsave(file.path(out_dir, paste0("QC_", library_id, "_2.pdf")), width = 34, height = 40, units = "cm")
write.csv(dataframe.obj, file.path(out_dir, paste0("QC_", library_id, "_2_before.csv")))
Frequencies <- table(obj@meta.data$orig.ident)
write.csv(Frequencies, file.path(out_dir, paste0("cells_before_", library_id, ".csv")))

## Filter low-quality cells ----------------------------------------------------------------
obj<- subset(obj, subset = nFeature_RNA > 200 & nFeature_RNA < 4000 & percent.mt < 5)
obj<- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)
obj<- NormalizeData(obj)
obj<- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
top10 <- head(VariableFeatures(obj), 10)
plot1 <- VariableFeaturePlot(obj)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1 + plot2
all.genes <- rownames(obj)
obj<- ScaleData(obj, features = all.genes)
obj<- RunPCA(obj, features = VariableFeatures(object = obj))
print(obj[["pca"]], dims = 1:5, nfeatures = 5)
VizDimLoadings(obj, dims = 1:2, reduction = "pca")
DimPlot(obj, reduction = "pca")
DimHeatmap(obj, dims = 1, cells = 500, balanced = TRUE)
DimHeatmap(obj, dims = 1:15, cells = 500, balanced = TRUE)
ElbowPlot(obj)
obj<- FindNeighbors(obj, dims = 1:15)
obj<- FindClusters(obj, resolution = 0.8)
obj<- RunUMAP(obj, dims = 1:15)
DimPlot(obj, reduction = "umap", label=TRUE, repel = TRUE, pt.size = 1, label.size = 5)
ggsave(file.path(out_dir, paste0("umap_", library_id, ".pdf")), width = 30, height = 30, units = "cm")


## Pre-process Seurat object for Doublet Finder(sctransform) -----------------------------------------------------------------------------------
obj <- SCTransform(obj)
obj <- RunPCA(obj)

## pK Identification (no ground-truth) ---------------------------------------------------------------------------------------
sweep.res.list <- paramSweep_v3(obj, PCs = 1:15, sct = TRUE)
sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
#delete plot and replot with axis and lables
plot(x = as.numeric(as.character(bcmvn$pK)), y = as.numeric(bcmvn$BCmetric), pch = 16, col = "#41b6c4", cex = 0.75, xlab="pK", ylab="BCmetric")
lines(x = as.numeric(as.character(bcmvn$pK)), y = bcmvn$BCmetric, col = "#41b6c4")
#determine number of pks by looking at first, highest peak of the plot -> change pk at "Run DoubletFinder"


# Homotypic Doublet Proportion Estimate -------------------------------------------------------------------------------------
annotations <- obj@meta.data$seurat_clusters
homotypic.prop <- modelHomotypic(annotations)
obj
nExp_poi <- round(par$doublet_rate*nrow(obj@meta.data))  ## expected doublet rate of the library
nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))

## Run DoubletFinder with varying classification stringencies ----------------------------------------------------------------
obj <- doubletFinder_v3(obj, PCs = 1:15, pN = 0.25, pK = par$pK, nExp = nExp_poi, reuse.pANN = FALSE, sct = TRUE)
pann <- grep("^pANN", colnames(obj@meta.data), value = TRUE)[1]
obj <- doubletFinder_v3(obj, PCs = 1:15, pN = 0.25, pK = par$pK, nExp = nExp_poi.adj, reuse.pANN = pann, sct = TRUE)
df_col <- tail(grep("^DF.classifications", colnames(obj@meta.data), value = TRUE), 1)
DimPlot(obj, reduction = "umap", pt.size = 1, group.by = df_col)
ggsave(file.path(out_dir, paste0("Doublets_", library_id, ".pdf")), width = 30, height = 30, units = "cm")
Doublets_obj <- table(obj@meta.data[[df_col]], obj@meta.data[[df_col]])
write.csv(Doublets_obj, file.path(out_dir, paste0("Doublets_", library_id, ".csv")))

## Subset Singlets ----------------------------------------------------------------
obj <- obj[, obj@meta.data[[df_col]] == "Singlet"]
DimPlot(obj, reduction = "umap", group.by = df_col)
ggsave(file.path(out_dir, paste0("Singlets_", library_id, ".pdf")), width = 30, height = 30, units = "cm")
DimPlot(obj, reduction = "umap", label=TRUE, repel = TRUE, pt.size = 1, label.size = 5)
ggsave(file.path(out_dir, paste0("Singlets_umap_", library_id, ".pdf")), width = 30, height = 30, units = "cm")

## Save Plots, tables and PP object ----------------------------------------------------------------
stat_QCfinal <- c(mean(obj@meta.data$nFeature_RNA),mean(obj@meta.data$nCount_RNA),mean(obj@meta.data$percent.mt))
name <- c('nFeature_RNA', 'nCount_RNA', 'percent_MT')
dataframe.obj <- data.frame(name, stat_QCfinal)
VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
ggsave(file.path(out_dir, paste0("QC_", library_id, "_2_final.pdf")), width = 34, height = 40, units = "cm")
write.csv(dataframe.obj, file.path(out_dir, paste0("QC_", library_id, "_2_final.csv")))
Frequencies <- table(obj@meta.data$orig.ident)
write.csv(Frequencies, file.path(out_dir, paste0("cells_final_", library_id, ".csv")))

saveRDS(obj, file.path(out_dir, paste0("", library_id, ".rds")))
