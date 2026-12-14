# ==============================================================================
# Piezo1 | pseudobulk DE Piezo1-KO vs WT at 12 months, non-immune populations (single-nucleus libraries)
#
# Panels : Fig. 4f (non-immune populations, 12 months; Prism),
#          Fig. 4g (Cardiomyocytes_DEGs.csv: volcano in Prism; pathway analysis in Metascape)
# Input  : data/piezo_harmony.rds
# Output : DEG/Piezo_effect/12_months_nuclei/deg_group.csv
#          DEG/Piezo_effect/12_months_nuclei/<cell type>/<cell type>_DEGs.csv, <cell type>_ranked_by_logFC.csv
# Notes  : Pseudobulk per library (ID) and cell type, edgeR likelihood-ratio test via Libra::run_de (neurorestore/Libra).
#          Sign in the published tables: avg_logFC > 0 = higher in Piezo1-KO, avg_logFC < 0 = higher in WT.
#          The published tables were generated with the Libra version of the time (2024/2025). The current
#          version reports the opposite sign for this script and removes lowly expressed genes before
#          testing; the direction can be checked against the <group>.exp columns of the output.
#          Written for Seurat 5.0; Libra reads the counts with GetAssayData(slot = "counts"), which current
#          SeuratObject versions no longer accept (there: pass count matrix and metadata to run_de).
# ==============================================================================
PIEZO_DIR <- Sys.getenv("PIEZO_DIR", unset = "~/piezo")

library(Libra)
library(dplyr)
library(Seurat)
library(openxlsx)
library(readr)

#Read in dataset----------------------------------------------------------------
piezo_harmony <- readRDS(file.path(PIEZO_DIR, "data/piezo_harmony.rds"))
table(piezo_harmony$Group, piezo_harmony$ID)
table(piezo_harmony$global, piezo_harmony$ID)

#exlcude nuclei and Myeloid for stromal celltypes only--------------------------
Idents(piezo_harmony) <- "sample"
nuclei <- subset(piezo_harmony, idents = "nuclei")
Idents(nuclei) <- "global"
nuclei <- subset(nuclei, idents = c("Myeloid", "B_cells", "NK_T"), invert = T)

#set default assay to RNA3
DefaultAssay(nuclei) <- "RNA"
Idents(nuclei) <- "global"
levels(nuclei)

#create correct wd
dir.create(file.path(PIEZO_DIR, "DEG/Piezo_effect/12_months_nuclei"), recursive = T)
setwd(file.path(PIEZO_DIR, "DEG/Piezo_effect/12_months_nuclei"))
getwd()

#Perform pseudo bulk analysis with LIRBA----------------------------------------

#check on relevant metadata
unique(nuclei$global)
unique(nuclei$ID)
unique(nuclei$Group)

#set correct factor for FC - check afterwards
Idents(nuclei) <- "Age"
Group_oi <- subset(nuclei, idents = "12_months")
Idents(nuclei) <- "Group"
Group_oi$Group <- factor(Group_oi$Group,
                              levels = c("KO", "WT"))
Idents(Group_oi) <- "Group"
levels(Group_oi)
table(Group_oi$ID, Group_oi$Group)
table(Group_oi$ID, Group_oi$global)
deg_group = run_de(Group_oi, de_family = 'pseudobulk', de_method = 'edgeR', de_type = 'LRT',
                   cell_type_col = "global", replicate_col = "ID", label_col = "Group")

#save DEGs
write.csv(deg_group,
          "deg_group.csv")

#Loop over all clusters for generating DEG output------------------------------
#load run_de output
deg_group <- read_csv("deg_group.csv", col_types = cols(...1 = col_skip()))

parent_directory <- file.path(PIEZO_DIR, "DEG/Piezo_effect/12_months_nuclei")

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
