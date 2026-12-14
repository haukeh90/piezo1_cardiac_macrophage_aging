# ==============================================================================
# Piezo1 | SenMayo senescence module (UCell) in wild-type hearts at 2 and 12 months
#
# Panels : Fig. 1e (UMAP of the smoothed score), 1f (mean score per cell type; Prism),
#          1g (ranked scores of myeloid cells at 2 and 12 months; Prism), 1d (UMAPs by age)
# Input  : data/piezo_harmony.rds
# Output : Figures/Fig1/plots/SCENMAYO_umap.pdf, WT_2_months_umap.pdf, WT_12_months_umap.pdf
#          Figures/Fig1/tables/mean_ucell_per_cluster.xlsx (1f), mean_scores.xlsx
#          SCENMAYO/SENMAYO_metadata_output.xlsx (per-cell scores, source of 1g)
# Notes  : Human SenMayo symbols are converted to mouse symbols by capitalisation.
#          UCell score, smoothed with SmoothKNN on the PCA embedding.
# ==============================================================================
PIEZO_DIR <- Sys.getenv("PIEZO_DIR", unset = "~/piezo")

library(Seurat)
library(ggplot2)
library(data.table)
library(dplyr)
library(openxlsx)

setwd(file.path(PIEZO_DIR, "Figures/Fig1"))
set.seed(123)

#Add SCENMAYO score to nuclei of WT mice----------------------------------------

piezo_harmony <- readRDS(file.path(PIEZO_DIR, "data/piezo_harmony.rds"))
Idents(piezo_harmony) <- "Group"
Group_oi <- subset(piezo_harmony, idents = "WT")
Idents(Group_oi) <- "Age"
Group_oi <- subset(Group_oi, idents = c("2_months", "12_months"))
table(Group_oi$ID, Group_oi$Age)
table(Group_oi$ID, Group_oi$global)
DimPlot(Group_oi)

#one identifier per mouse: library ID without the modality suffix (_c cells, _n nuclei)
Group_oi$replicates <- sub("_[cn]$", "", Group_oi$ID)

library(UCell)
SENMAYO_signature <- c("CDKN2A", "CDKN1A", "ACVR1B", "ANG", "ANGPT1", "ANGPTL4", "AREG", "AXL", "BEX3",
                       "BMP2", "BMP6", "C3", "CCL1", "CCL13", "CCL16", "CCL2", "CCL20", "CCL24", "CCL26",
                       "CCL3", "CCL3L1", "CCL4", "CCL5", "CCL7", "CCL8", "CD55", "CD9", "CSF1", "CSF2",
                       "CSF2RB", "CST4", "CTNNB1", "CTSB", "CXCL1", "CXCL10", "CXCL12", "CXCL16", "CXCL2",
                       "CXCL3", "CXCL8", "CXCR2", "EDN1", "EGF", "EGFR", "EREG", "ESM1", "ETS2",
                       "FAS", "FGF1", "FGF2", "FGF7", "GDF15", "GEM", "GMFG", "HGF", "HMGB1", "ICAM1",
                       "ICAM3", "IGF1", "IGFBP1", "IGFBP2", "IGFBP3", "IGFBP4", "IGFBP5", "IGFBP6", "IGFBP7",
                       "IL10", "IL13", "IL15", "IL18", "IL1A", "IL1B", "IL2", "IL32", "IL6", "IL6ST", "IL7",
                       "INHA", "IQGAP2", "ITGA2", "ITPKA", "JUN", "KITLG", "LCP1", "MIF", "MMP1", "MMP10",
                       "MMP12", "MMP13", "MMP14", "MMP2", "MMP3", "MMP9", "NAP1L4", "NRG1", "PAPPA",
                       "PECAM1", "PGF", "PIGF", "PLAT", "PLAU", "PLAUR", "PTBP1", "PTGER2", "PTGES",
                       "RPS6KA5", "SCAMP4", "SELPLG", "SEMA3F", "SERPINB4", "SERPINE1", "SERPINE2", "SPP1",
                       "SPX", "TIMP2", "TNF", "TNFRSF10C", "TNFRSF11B", "TNFRSF1A", "TNFRSF1B", "TUBGCP2",
                       "VEGFA", "VEGFC", "VGF", "WNT16", "WNT2")
#listEnsemblArchives()
#human <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl", host = "https://may2024.archive.ensembl.org")
#mouse <- useEnsembl(biomart = "genes", dataset = "mmusculus_gene_ensembl", host = "https://may2024.archive.ensembl.org")

#SENMAYO_signature
#human_to_mouse <- getLDS(attributes = c("hgnc_symbol"),
#                        filters = "hgnc_symbol",
#                       values = SENMAYO_signature,
#                      mart = human,
#                     attributesL = c("mgi_symbol"),
#                    martL = mouse,
#                   uniqueRows = TRUE)

SENMAYO_signature <- paste0(toupper(substr(SENMAYO_signature, 1, 1)), tolower(substr(SENMAYO_signature, 2, nchar(SENMAYO_signature))))
SENMAYO_signature <- list(
  SENMAYO_signature = c(SENMAYO_signature))

#Add as AUCell
Group_oi <- AddModuleScore_UCell(Group_oi, features = SENMAYO_signature, assay = "RNA")

Group_oi@meta.data$SENMAYO_signature_UCell

#Preview as Featureplots
Group_oi <- SmoothKNN(Group_oi, signature.names = c("SENMAYO_signature_UCell"),
                      reduction="pca")
Group_oi@meta.data$SENMAYO_signature_UCell_kNN
FeaturePlot(Group_oi, features = c("SENMAYO_signature_UCell", "SENMAYO_signature_UCell_kNN"), order = T, raster = F) &
  scale_color_viridis_c(option = "magma")

FeaturePlot(Group_oi, features = c("SENMAYO_signature_UCell_kNN"), order = T, raster = F, pt.size = 2) &
  scale_color_viridis_c(option = "inferno") & NoLegend() & NoAxes() & labs(title = NULL)
ggsave("plots/SCENMAYO_umap.jpg", units = "cm", height = 16, width = 18)
ggsave("plots/SCENMAYO_umap.pdf", units = "cm", height = 16, width = 18)


#Now proceed with Whisker plots and test----------------------------------------
head(Group_oi@meta.data)

# Extract relevant metadata
meta_data <- Group_oi@meta.data

# Ensure Age is a factor with correct levels
meta_data$Age <- factor(meta_data$Age, levels = c("2_months", "12_months"))

# Aggregate the scores by global and age
library(dplyr)
library(tidyr)
score_by_global_age <- meta_data %>%
  group_by(global, Age) %>%
  summarize(mean_score = mean(SENMAYO_signature_UCell, na.rm = TRUE))

# Check the results
head(score_by_global_age)

# Perform Wilcoxon test for each global group
stat_test_global_age <- meta_data %>%
  group_by(global) %>%
  summarize(p_value = wilcox.test(SENMAYO_signature_UCell ~ Age)$p.value)
stat_test_global_age$p_adj <- p.adjust(stat_test_global_age$p_value, method = "BH")

# Check the results
print(stat_test_global_age)

meta_subset <- meta_data[, c("SENMAYO_signature_UCell", "SENMAYO_signature_UCell_kNN", "Age", "global", "Group")]
openxlsx::write.xlsx(meta_subset, file = file.path(PIEZO_DIR, "SCENMAYO/SENMAYO_metadata_output.xlsx"))
openxlsx::write.xlsx(meta_subset, file = file.path(PIEZO_DIR, "Figures/Fig2/tables/SENMAYO_metadata_output.xlsx"))

#DimPlot 2 and 12 months
Idents(Group_oi) <- "Age"
levels(Group_oi)
WT_12_months <- subset(Group_oi, idents = "12_months")
DimPlot(WT_12_months, group.by = "Age", cols = "#d7191c", pt.size = 1) & NoLegend() & NoAxes() & labs(title = NULL)
ggsave("plots/WT_12_months_umap.pdf",
       units = "cm", height = 18, width = 24)
ggsave("plots/WT_12_months_umap.jpg",
       units = "cm", height = 18, width = 24)

#ND plot
Idents(Group_oi) <- "Age"
levels(Group_oi)
WT_2_months <- subset(Group_oi, idents = "2_months")
DimPlot(WT_2_months, group.by = "Age", cols = "#2c7bb6", pt.size = 1) & NoLegend() & NoAxes() & labs(title = NULL)
ggsave("plots/WT_2_months_umap.pdf",
       units = "cm", height = 18, width = 24)
ggsave("plots/WT_2_months_umap.jpg",
       units = "cm", height = 18, width = 24)

#claculate mean score per replicate --------------------------------------------

#get md
md <- Group_oi@meta.data %>% as.data.table

#subset fo columns of interest
head(md)
subset_md <- md[, .SD, .SDcols = c("replicates", "Age", "global", grep("UCell", colnames(md), value = TRUE))]
head(subset_md)
class(subset_md)

#calculate mean for scores in each patient in each cluster
mean_scores <- subset_md[, lapply(.SD, mean, na.rm = TRUE),
                         by = .(replicates, global, Age),
                         .SDcols = patterns("_UCell")]
openxlsx::write.xlsx(mean_scores,
                     "tables/mean_scores.xlsx", asTable =F, rowNames =T)

#get mean score per cluster
mean_ucell_per_cluster <- subset_md %>%
  group_by(global) %>%
  summarise(mean_SENMAYO_UCell = mean(SENMAYO_signature_UCell, na.rm = TRUE),
            mean_SENMAYO_UCell_kNN = mean(SENMAYO_signature_UCell_kNN, na.rm = TRUE))
print(mean_ucell_per_cluster)
openxlsx::write.xlsx(mean_ucell_per_cluster,
                     "tables/mean_ucell_per_cluster.xlsx", asTable =F, rowNames =T)
