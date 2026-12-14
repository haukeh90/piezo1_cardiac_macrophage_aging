# ==============================================================================
# Piezo1 | GSEA of the age effect in TLF and MHCII macrophages
#
# Panels : Fig. 2d (TLF), 2e (MHCII)
# Input  : final_macrophage_reclustering/DEG_Age_WT/TLF/TLF_DEGs.csv, MHCII/MHCII_DEGs.csv
#          (02_differential_expression/DE_age_WT_myeloid_subsets.R)
# Output : final_macrophage_reclustering/DEG_Age_WT/TLF/selected_genesets.pdf, gse_TLF.xlsx
#          final_macrophage_reclustering/DEG_Age_WT/MHCII/selected_MHCII.pdf, gse_MHCII.xlsx
# Notes  : clusterProfiler::gseGO on all genes ranked by avg_logFC (positive = higher at 2 months).
#          Result tables depend on the GO annotation version of org.Mm.eg.db.
#          Published panels: org.Mm.eg.db 3.19.1. With later annotation versions the adjusted p values shift
#          and 'antigen receptor-mediated signaling pathway' (Fig. 2e) does not pass pvalueCutoff = 0.05.
# ==============================================================================
PIEZO_DIR <- Sys.getenv("PIEZO_DIR", unset = "~/piezo")

#Perform GSEA on TLF Gene Signatures----------------------------------------
library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)
library(ggplot2)

#read in file
TLF_DEGs <- readr::read_csv(file.path(PIEZO_DIR, "final_macrophage_reclustering/DEG_Age_WT/TLF/TLF_DEGs.csv"))
head(TLF_DEGs)

# Check whether gene names are unique
if (sum(duplicated(TLF_DEGs$gene)) == 0) {
  cat("All gene names in the column are unique.\n")
} else {
  cat("There are duplicate gene names in the column.\n")
}

# Remove NAs if any exist in relevant columns
TLF_DEGs <- na.omit(TLF_DEGs)

# Identify duplicates
duplicates <- TLF_DEGs$gene[duplicated(TLF_DEGs$gene)]
print(duplicates)

# Remove duplicates by keeping the first occurrence
TLF_DEGs <- TLF_DEGs[!duplicated(TLF_DEGs$gene), ]

# Set up gene list for GSEA with logFC values
# Name the vector with gene symbols
gene_list <- TLF_DEGs$avg_logFC
names(gene_list) <- TLF_DEGs$gene

# Sort the list in decreasing order (required for clusterProfiler)
gene_list <- sort(gene_list, decreasing = TRUE)

# Run GSEA with updated gene list
gse <- gseGO(geneList = gene_list,
             ont = "all",
             keyType = "SYMBOL",
             minGSSize = 50,
             maxGSSize = 500,
             pvalueCutoff = 0.05,
             verbose = TRUE,
             OrgDb = org.Mm.eg.db,
             pAdjustMethod = "BH",
             seed = 123)

## Convert gse to a data frame first
gse_df <- as.data.frame(gse) %>%
  mutate(Nummerierung = 1:nrow(.))

head(gse_df)

# Plotting results
library(DOSE)


# GSEA plots
# Plot for specific gene sets (e.g., top or notable results)
gseaplot2(gse, geneSetID = c("GO:0005216", "GO:0009612", "GO:0019722"), pvalue_table = FALSE, base_size = 19,
          color = c("#08519C", "#56B4E9", "#377EB8"), ES_geom = "line")
ggsave(file.path(PIEZO_DIR, "final_macrophage_reclustering/DEG_Age_WT/TLF/selected_genesets.pdf"), units = "cm",
       height = 16, width = 20)

gseaplot2(gse, geneSetID = c("GO:0006119", "GO:0098803", "GO:0000313"), pvalue_table = FALSE, base_size = 19,
          color = c("#08519C", "#377EB8", "#56B4E9"), ES_geom = "line")
ggsave(file.path(PIEZO_DIR, "final_macrophage_reclustering/DEG_Age_WT/TLF/selected_genesets_down.pdf"), units = "cm",
       height = 16, width = 20)

openxlsx::write.xlsx(gse_df, asTable = T,
                     file.path(PIEZO_DIR, "final_macrophage_reclustering/DEG_Age_WT/TLF/gse_TLF.xlsx"))

#Perform GSEA on MHCII Gene Signatures----------------------------------------
library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)
library(ggplot2)

#read in file
MHCII_DEGs <- readr::read_csv(file.path(PIEZO_DIR, "final_macrophage_reclustering/DEG_Age_WT/MHCII/MHCII_DEGs.csv"))
head(MHCII_DEGs)

# Check whether gene names are unique
if (sum(duplicated(MHCII_DEGs$gene)) == 0) {
  cat("All gene names in the column are unique.\n")
} else {
  cat("There are duplicate gene names in the column.\n")
}

# Remove NAs if any exist in relevant columns
MHCII_DEGs <- na.omit(MHCII_DEGs)

# Identify duplicates
duplicates <- MHCII_DEGs$gene[duplicated(MHCII_DEGs$gene)]
print(duplicates)

# Remove duplicates by keeping the first occurrence
MHCII_DEGs <- MHCII_DEGs[!duplicated(MHCII_DEGs$gene), ]

# Set up gene list for GSEA with logFC values
# Name the vector with gene symbols
gene_list <- MHCII_DEGs$avg_logFC
names(gene_list) <- MHCII_DEGs$gene

# Sort the list in decreasing order (required for clusterProfiler)
gene_list <- sort(gene_list, decreasing = TRUE)

# Run GSEA with updated gene list
gse <- gseGO(geneList = gene_list,
             ont = "all",
             keyType = "SYMBOL",
             minGSSize = 50,
             maxGSSize = 500,
             pvalueCutoff = 0.05,
             verbose = TRUE,
             OrgDb = org.Mm.eg.db,
             pAdjustMethod = "BH",
             seed = 123)

## Convert gse to a data frame first
gse_df <- as.data.frame(gse) %>%
  mutate(Nummerierung = 1:nrow(.))

head(gse_df)

# Plotting results
library(DOSE)


# GSEA plots
# Plot for specific gene sets (e.g., top or notable results)
gseaplot2(gse, geneSetID = "GO:0015267", pvalue_table = TRUE, ES_geom = "line")
gseaplot2(gse, geneSetID = c("GO:0015267", "GO:0050851", "GO:0005262"), pvalue_table = FALSE, base_size = 19,
          color = c("#31A354", "#006D2C", "#66C2A4"), ES_geom = "line")
ggsave(file.path(PIEZO_DIR, "final_macrophage_reclustering/DEG_Age_WT/MHCII/selected_MHCII.pdf"), units = "cm",
       height = 16, width = 20)
openxlsx::write.xlsx(gse_df, asTable = T,
                     file.path(PIEZO_DIR, "final_macrophage_reclustering/DEG_Age_WT/MHCII/gse_MHCII.xlsx"))
