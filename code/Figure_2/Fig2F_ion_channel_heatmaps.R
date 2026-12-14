# ==============================================================================
# Piezo1 | mechanosensitive ion channel expression per myeloid subset and age (wild type)
#
# Panels : Fig. 2f (one heatmap per subset, 2 vs 12 months)
# Input  : final_macrophage_reclustering/data/Myeloid_final.rds
# Output : final_macrophage_reclustering/plots/Heatmaps_channels_age/Heatmap_<subset>.pdf
# Notes  : Average expression per age group (AverageExpression), scaled per subset across the channel genes.
# ==============================================================================
PIEZO_DIR <- Sys.getenv("PIEZO_DIR", unset = "~/piezo")

library(Seurat)
library(ggplot2)

#Heatmaps of mechanosensitive ion channels per subset and age-------------------

library(pheatmap)
library(RColorBrewer)

#load object
Myeloid_final <- readRDS(file.path(PIEZO_DIR, "final_macrophage_reclustering/data/Myeloid_final.rds"))

#remove 6 months data
Idents(Myeloid_final) <- "Age"
Myeloid_final <- subset(Myeloid_final, idents = "6_months", invert = T)
Idents(Myeloid_final) <- "Group"
Myeloid_final_WT <- subset(Myeloid_final, idents = "WT")
unique(Myeloid_final_WT$Age)
unique(Myeloid_final_WT$Group)
Idents(Myeloid_final_WT) <- "annotation"

# Define heatmap colors
heatmap_colors <- colorRampPalette(rev(brewer.pal(9, "RdBu")))(100)

# Define clusters to loop through
clusters <- unique(Myeloid_final_WT$annotation)

#define genes of inerest
ion_channels <- c("Piezo1", "Piezo2", "Trpv4", "Trpm4", "Trpc6", "Pkd1", "Pkd2", "Kcna5","Kcnj2")

# Create output directory if it doesn't exist
setwd(file.path(PIEZO_DIR, "final_macrophage_reclustering/plots"))
if (!dir.exists("Heatmaps_channels_age")) {
  dir.create("Heatmaps_channels_age", recursive = TRUE)
}

# Loop over each cluster
for (cluster in clusters) {
  subset_obj <- subset(Myeloid_final_WT, idents = cluster)
  Idents(subset_obj) <- "Age"

  # Compute average expression
  cluster_averages <- AverageExpression(object = subset_obj,
                                        assay = "RNA5",
                                        return.seurat = FALSE,
                                        group.by = "Age",
                                        features = ion_channels)
  cluster_averages_df <- as.data.frame(cluster_averages$RNA)

  # Generate heatmap
  heatmap <- pheatmap(cluster_averages_df,
                      scale = "column",
                      cluster_rows = FALSE,
                      cluster_cols = FALSE,
                      color = heatmap_colors,
                      na_col = "white",
                      cellwidth = 20,
                      cellheight = 40,
                      border_color = "white")

  # Save heatmap
  ggsave(plot = heatmap,
         filename = paste0("Heatmaps_channels_age/Heatmap_", gsub("_cells", "", cluster), ".pdf"),
         width = 4, height = 15, units = "cm")
}
