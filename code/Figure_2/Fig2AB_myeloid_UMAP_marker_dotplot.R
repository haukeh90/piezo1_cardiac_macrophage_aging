# ==============================================================================
# Piezo1 | UMAP of myeloid subsets and marker dot plot
#
# Panels : Fig. 2a (UMAP), 2b (dot plot of the top 5 markers per subset)
# Input  : final_macrophage_reclustering/data/Myeloid_final.rds
# Output : final_macrophage_reclustering/plots/umap_for_figure_*.pdf, Dotplot_annotated_*.pdf
# ==============================================================================
PIEZO_DIR <- Sys.getenv("PIEZO_DIR", unset = "~/piezo")

library(Seurat)
library(ggplot2)
library(dplyr)
set.seed(123)

#Plot UMAP for Figure-----------------------------------------------------------
Myeloid_final <- readRDS(file.path(PIEZO_DIR, "final_macrophage_reclustering/data/Myeloid_final.rds"))
Idents(Myeloid_final) <- "annotation"
levels(Myeloid_final)

#create colour scheme
sampled_colors <- c("#a6cee3",
                    "#1f78b4",
                    "#b2df8a",
                    "#33a02c",
                    "#fb9a99",
                    "#e31a1c",
                    "#fdbf6f",
                    "#ff7f00",
                    "#cab2d6",
                    "#6a3d9a",
                    "#ffff99",
                    "#b15928")

num_colors <- 13
color_palette <- colorRampPalette(sampled_colors)
created_colors <- color_palette(num_colors)

# Extract UMAP coordinates
umap_data <- FetchData(Myeloid_final, vars = c("umapharmony_1", "umapharmony_2", "annotation"))
umap_data$color <- created_colors[as.numeric(factor(umap_data$annotation))]

# Plot using ggplot2 with black border
ggplot(umap_data, aes(x = umapharmony_1, y = umapharmony_2, color = annotation)) +
  geom_point(size = 5, alpha = 0.8) +
  scale_color_manual(values = created_colors) +
  theme_void() +
  theme(legend.position = "none")

ggsave(file.path(PIEZO_DIR, "final_macrophage_reclustering/plots/umap_for_figure_wo_legend.pdf"),
       units = "cm", height = 18, width = 24)

ggplot(umap_data, aes(x = umapharmony_1, y = umapharmony_2, fill = annotation)) +
  geom_point(shape = 21, size = 5, stroke = 0, color = "lightgrey", alpha = 0.8) +
  scale_fill_manual(values = created_colors) +
  theme_void() +  # Removes grid and axis, but keeps the legend
  theme(legend.position = "right")  # Places legend on the right (default)
ggsave(file.path(PIEZO_DIR, "final_macrophage_reclustering/plots/umap_for_figure_with_legend.pdf"),
       units = "cm", height = 18, width = 24)

#Plot cluster defining Genes as Dotplot-----------------------------------------
library(dplyr)
Idents(Myeloid_final) <- "annotation"
annotated_markers <- FindAllMarkers(Myeloid_final, min.pct = 0.25, only.pos = T, logfc.threshold = 0.2, densify = T)

#Dotplot
significant_harmony_markers <- subset(annotated_markers, p_val_adj < 0.05)
head(significant_harmony_markers)
significant_harmony_markers %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC) -> top10
duplicated_genes_list <- top10$gene[duplicated(top10$gene)]
print(duplicated_genes_list)
unique_genes_mask <- !duplicated(top10$gene)
unique_top10 <- top10[unique_genes_mask, ]
unique_top10 %>%
  group_by(cluster) %>%
  top_n(n = 5, wt = avg_log2FC) -> top5
DotPlot(Myeloid_final, features = top5$gene, cols = "RdBu", group.by = "annotation") &
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
ggsave(file.path(PIEZO_DIR, "final_macrophage_reclustering/plots/Dotplot_annotated_w_legend.pdf"),
       units = "cm", height = 14, width = 48)
DotPlot(Myeloid_final, features = top5$gene, cols = "RdBu", group.by = "annotation", dot.scale = 10) &
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) & NoLegend()
ggsave(file.path(PIEZO_DIR, "final_macrophage_reclustering/plots/Dotplot_annotated_wo_legend.pdf"),
       units = "cm", height = 14, width = 48)
