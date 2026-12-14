# ==============================================================================
# Piezo1 | pseudobulk DE 2 vs 12 months, wild type, myeloid subsets
#
# Panels : Fig. 2c (share of regulated genes per subset from the result table, Prism),
#          input of the GSEA in Fig. 2d-e (TLF_DEGs.csv, MHCII_DEGs.csv)
# Input  : final_macrophage_reclustering/data/Myeloid_final.rds (see 01_object_generation/03_myeloid_subclustering.R)
# Output : final_macrophage_reclustering/DEG_Age_WT/deg_group.csv
#          final_macrophage_reclustering/DEG_Age_WT/<subset>/<subset>_DEGs.csv, <subset>_ranked_by_logFC.csv
# Notes  : Pseudobulk per library (ID) and cell type, edgeR likelihood-ratio test via Libra::run_de (neurorestore/Libra).
#          Sign in the published tables: avg_logFC > 0 = higher at 2 months, avg_logFC < 0 = higher at 12 months.
#          The published tables were generated with the Libra version of the time (2024/2025). The current
#          version reports the opposite sign for this script and removes lowly expressed genes before
#          testing; the direction can be checked against the <group>.exp columns of the output.
#          Written for Seurat 5.0; Libra reads the counts with GetAssayData(slot = "counts"), which current
#          SeuratObject versions no longer accept (there: pass count matrix and metadata to run_de).
# ==============================================================================
PIEZO_DIR <- Sys.getenv("PIEZO_DIR", unset = "~/piezo")

#Perfomr DEG analysis with LIBRA and EdgR---------------------------------------
library(Libra)
library(dplyr)
library(Seurat)
library(openxlsx)
library(readr)
set.seed(123)

#Read in dataset----------------------------------------------------------------
Myeloid_final <- readRDS(file.path(PIEZO_DIR, "final_macrophage_reclustering/data/Myeloid_final.rds"))
table(Myeloid_final$Group, Myeloid_final$ID)
table(Myeloid_final$global, Myeloid_final$ID)

#exlcude cells and Myeloid for stromal celltypes only--------------------------
Idents(Myeloid_final) <- "sample"
levels(Myeloid_final)

#set default assay to RNA3
DefaultAssay(Myeloid_final) <- "RNA"
Idents(Myeloid_final) <- "annotation"
levels(Myeloid_final)

#create correct wd
dir.create(file.path(PIEZO_DIR, "final_macrophage_reclustering/DEG_Age_WT"), recursive = T)
setwd(file.path(PIEZO_DIR, "final_macrophage_reclustering/DEG_Age_WT"))
getwd()

#Perform pseudo bulk analysis with LIRBA----------------------------------------

#check on relevant metadata
unique(Myeloid_final$annotation)
unique(Myeloid_final$ID)
unique(Myeloid_final$Group)

#set correct factor for FC - check afterwards
Idents(Myeloid_final) <- "Group"
Myeloid_final <- subset(Myeloid_final, idents = "WT")
levels(Myeloid_final)
Idents(Myeloid_final) <- "Age"
Group_oi <- subset(Myeloid_final, idents = c("2_months", "12_months"))
Group_oi$Age <- factor(Group_oi$Age,
                         levels = c("2_months", "12_months"))
Idents(Group_oi) <- "Age"
levels(Group_oi)
table(Group_oi$ID, Group_oi$Age)
table(Group_oi$ID, Group_oi$annotation)
deg_group = run_de(Group_oi, de_family = 'pseudobulk', de_method = 'edgeR', de_type = 'LRT',
                   cell_type_col = "annotation", replicate_col = "ID", label_col = "Age")

#save DEGs
write.csv(deg_group,
          "deg_group.csv")

#Loop over all clusters for generating DEG output------------------------------
#load run_de output
deg_group <- read_csv("deg_group.csv", col_types = cols(...1 = col_skip()))

parent_directory <- file.path(PIEZO_DIR, "final_macrophage_reclustering/DEG_Age_WT")

folder_names <- unique(deg_group$cell_type)
folder_names

# Create subfolders based on the vector
for (folder_name in folder_names) {
  subfolder_path <- file.path(parent_directory, folder_name)
  dir.create(subfolder_path, recursive = TRUE, showWarnings = T)
  if (file.exists(subfolder_path)) {
    cat("Subfolder", folder_name, "created successfully.\n")
  } else {
    warning("Failed to create subfolder", folder_name)
  }
}

# Export the full result table and the gene list ranked by fold change per cell type
for (cluster_id in unique(deg_group$cell_type)) {

  current_folder <- file.path(parent_directory, as.character(cluster_id))

  cluster_df <- deg_group[deg_group$cell_type == cluster_id, ]

  result_file <- file.path(current_folder, paste0(cluster_id, "_DEGs.csv"))
  write.csv(cluster_df, file = result_file, row.names = FALSE)

  ranked <- cluster_df[order(cluster_df$avg_logFC, decreasing = TRUE), ]
  write.csv(ranked, row.names = FALSE,
            file.path(current_folder, paste0(cluster_id, "_ranked_by_logFC.csv")))
}
