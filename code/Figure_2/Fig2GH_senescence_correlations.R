# ==============================================================================
# Piezo1 | correlation of the SenMayo score with ion channel activity and Piezo1 expression
#
# Panels : Fig. 2g (channel activity signature), 2h (Piezo1 expression)
# Input  : final_macrophage_reclustering/data/Myeloid_final.rds
#          final_macrophage_reclustering/tables/GO_term_summary_Channel_activty.xlsx (gene list of the GO term, column 'Symbol')
# Output : final_macrophage_reclustering/plots/LR_piezo_Senmayo.pdf, LR_Channel_SENMAYO.pdf
# Notes  : Wild-type myeloid cells; mean per library (2, 6 and 12 months), Pearson correlation.
#          SenMayo list without Pecam1, Plaur and Rps6ka5 (123 genes) in both parts.
#          The published Fig. 2h was computed with these three genes included (r = -0.63, p = 0.021);
#          with the list used here the result is r = -0.69, p = 0.009.
#          r and p are printed (cor_result) and were added to the panels by hand.
# ==============================================================================
PIEZO_DIR <- Sys.getenv("PIEZO_DIR", unset = "~/piezo")

#Piezo and SenMayo-------------------------------------------------------------
library(Seurat)
library(UCell)
library(dplyr)

#Read in Myeloid
Myeloid_final <- readRDS(file.path(PIEZO_DIR, "final_macrophage_reclustering/data/Myeloid_final.rds"))
Idents(Myeloid_final) <- "Group"
Myeloid_final_WT <- subset(Myeloid_final, idents = "WT")

#Add SenMayo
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
                       "PGF", "PIGF", "PLAT", "PLAU", "PTBP1", "PTGER2", "PTGES",
                       "SCAMP4", "SELPLG", "SEMA3F", "SERPINB4", "SERPINE1", "SERPINE2", "SPP1",
                       "SPX", "TIMP2", "TNF", "TNFRSF10C", "TNFRSF11B", "TNFRSF1A", "TNFRSF1B", "TUBGCP2",
                       "VEGFA", "VEGFC", "VGF", "WNT16", "WNT2")

SENMAYO_signature <- paste0(toupper(substr(SENMAYO_signature, 1, 1)), tolower(substr(SENMAYO_signature, 2, nchar(SENMAYO_signature))))
SENMAYO_signature <- list(
  SENMAYO_signature = c(SENMAYO_signature))

#Add as AUCell
Myeloid_final_WT <- AddModuleScore_UCell(Myeloid_final_WT, features = SENMAYO_signature, assay = "RNA5")
Myeloid_final_WT <- SmoothKNN(Myeloid_final_WT, signature.names = c("SENMAYO_signature_UCell"),
                              reduction="pca")

unique(Myeloid_final_WT$ID)
unique(Myeloid_final_WT$Age)

library(ggplot2)

#Correlation across biological replicates------------------------------------

# Fetch Piezo1 expression
Piezo1_expr <- FetchData(Myeloid_final_WT, vars = "Piezo1")

# Build a dataframe with required variables
df <- Myeloid_final_WT@meta.data
df$Piezo1 <- Piezo1_expr$Piezo1
df <- df[, c("ID", "Age", "SENMAYO_signature_UCell_kNN", "Piezo1")]
#df <- df %>% filter(Age != "6_months")

# Calculate mean expression per replicate (ID) and Age
summary_df <- df %>%
  group_by(ID, Age) %>%
  summarise(
    mean_SENMAYO = mean(SENMAYO_signature_UCell_kNN, na.rm = TRUE),
    mean_Piezo1 = mean(Piezo1, na.rm = TRUE),
    .groups = "drop"
  )

# View the summary
print(summary_df)

# Correlation across replicates
cor_result <- cor.test(summary_df$mean_SENMAYO, summary_df$mean_Piezo1, method = "pearson")

# Print correlation result
print(cor_result)

# Add the correlation result to the plot (optional)
cor_val <- round(cor(summary_df$mean_SENMAYO, summary_df$mean_Piezo1), 2)
p_val <- signif(cor.test(summary_df$mean_SENMAYO, summary_df$mean_Piezo1)$p.value, 2)
ggplot(summary_df, aes(x = mean_SENMAYO, y = mean_Piezo1, color = Age)) +
  geom_point(size = 4) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dashed") +
  annotate("text", x = min(summary_df$mean_SENMAYO), y = max(summary_df$mean_Piezo1),
           label = paste0("r = ", cor_val, ", p = ", p_val), hjust = 0, size = 5) +
  scale_color_manual(values = c("2_months" = "#1f77b4",
                                "6_months" = "#ff7f0e",
                                "12_months" = "#2ca02c")) +
  labs(
    title = "Correlation of SENMAYO and Piezo1 Expression Across Replicates",
    x = "Mean SENMAYO Signature (UCell Score)",
    y = "Mean Piezo1 Expression",
    color = "Age"
  ) +
  theme_minimal(base_size = 14)

#alt +
ggplot(summary_df, aes(x = mean_SENMAYO, y = mean_Piezo1)) +
  geom_smooth(method = "lm", se = TRUE, color = "steelblue", fill = "lightblue", size = 1.2) +
  labs(
    x = "Mean SENMAYO Signature (UCell Score)",
    y = "Mean Piezo1 Expression",
    title = "Linear Regression of SENMAYO Signature vs Piezo1 Expression in Myeloid Cells"
  ) +
  theme_minimal(base_size = 14) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.05))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) + annotate("text",
                                                                         x = min(summary_df$mean_SENMAYO),
                                                                         y = max(summary_df$mean_Piezo1),
                                                                         label = paste0("r = ", cor_val, ", p = ", p_val),
                                                                         hjust = 0, size = 5)

ggplot(summary_df, aes(x = mean_SENMAYO, y = mean_Piezo1)) +
  geom_smooth(method = "lm", se = TRUE, color = "steelblue", fill = "lightblue", size = 1.2) +
  labs(
    x = "Mean SENMAYO Signature",
    y = "Mean Piezo1 Expression",
    title = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank()  # Remove all grid lines
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.05))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.05)))
ggsave(file.path(PIEZO_DIR, "final_macrophage_reclustering/plots/LR_piezo_Senmayo.pdf"),
       units = "cm", height = 12, width = 16)

#Check on correltaion of SenMAyo and Channel Acitivy----------------------------
library(Seurat)
library(UCell)
library(dplyr)

#Read in Myeloid
Myeloid_final <- readRDS(file.path(PIEZO_DIR, "final_macrophage_reclustering/data/Myeloid_final.rds"))
Idents(Myeloid_final) <- "Group"
Myeloid_final_WT <- subset(Myeloid_final, idents = "WT")

#Add SenMayo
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
                       "PGF", "PIGF", "PLAT", "PLAU", "PTBP1", "PTGER2", "PTGES",
                       "SCAMP4", "SELPLG", "SEMA3F", "SERPINB4", "SERPINE1", "SERPINE2", "SPP1",
                       "SPX", "TIMP2", "TNF", "TNFRSF10C", "TNFRSF11B", "TNFRSF1A", "TNFRSF1B", "TUBGCP2",
                       "VEGFA", "VEGFC", "VGF", "WNT16", "WNT2")

SENMAYO_signature <- paste0(toupper(substr(SENMAYO_signature, 1, 1)), tolower(substr(SENMAYO_signature, 2, nchar(SENMAYO_signature))))


#Add Channel Activtiy
GO_term_summary_Channel_activty <- readxl::read_excel(file.path(PIEZO_DIR, "final_macrophage_reclustering/tables/GO_term_summary_Channel_activty.xlsx"))
head(GO_term_summary_Channel_activty)
Channel_activity <- unique(as.character(GO_term_summary_Channel_activty$Symbol))
signatures <- list(
  SENMAYO_signature = c(SENMAYO_signature),
  Channel_activity = c(Channel_activity))

#Add as AUCell
Myeloid_final_WT <- AddModuleScore_UCell(Myeloid_final_WT, features = signatures, assay = "RNA5")
Myeloid_final_WT <- SmoothKNN(Myeloid_final_WT, signature.names = c("SENMAYO_signature_UCell",
                                                                    "Channel_activity_UCell"),
                              reduction="pca")


# Build a metadata dataframe
df <- Myeloid_final_WT@meta.data
df <- df[, c("ID", "Age", "SENMAYO_signature_UCell_kNN", "Channel_activity_UCell_kNN")]

# Calculate mean UCell scores per replicate (ID) and Age
summary_df <- df %>%
  group_by(ID, Age) %>%
  summarise(
    mean_SENMAYO = mean(SENMAYO_signature_UCell_kNN, na.rm = TRUE),
    mean_Channel = mean(Channel_activity_UCell_kNN, na.rm = TRUE),
    .groups = "drop"
  )

# Perform Pearson correlation
cor_result <- cor.test(summary_df$mean_SENMAYO, summary_df$mean_Channel, method = "pearson")
cor_val <- round(cor_result$estimate, 2)
p_val <- signif(cor_result$p.value, 2)

# Plot the correlation
p <- ggplot(summary_df, aes(x = mean_SENMAYO, y = mean_Channel)) +
  geom_smooth(method = "lm", se = TRUE, color = "steelblue", fill = "lightblue", size = 1.2) +
  labs(
    x = "Mean SENMAYO Signature",
    y = "Mean Channel Activity Signature",
    title = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank()
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.05))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.05)))

# Save plot
ggsave(file.path(PIEZO_DIR, "final_macrophage_reclustering/plots/LR_Channel_SENMAYO.pdf"),
       plot = p, units = "cm", height = 12, width = 16)

# Print correlation results (optional)
print(cor_result)
