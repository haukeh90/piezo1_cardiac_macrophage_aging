# ==============================================================================
# Piezo1 | PIEZO1 in human cardiac myeloid subsets (pseudobulk per donor)
#
# Panels : Fig. 2j (violin plots and Wilcoxon tests in Prism from the exported table)
# Input  : data/hf_Myeloid.rds: myeloid cells of the integrated human heart resource (Bleckwehl et al.),
#          see the data availability statement of the paper
# Output : Supplement/human_analysis/prism_three_groups_long.xlsx, prism_three_groups_wide.xlsx
# Notes  : Control donors only; mean PIEZO1 per donor and myeloid subset (at least 5 cells).
#          The exported table carries the 10-year age bin of each donor (Age_bin); donors were grouped
#          into 20-49 and 50-79 years in Prism.
#          Written for Seurat 5.0 (GetAssayData(slot = ); layer = in current SeuratObject versions).
# ==============================================================================
PIEZO_DIR <- Sys.getenv("PIEZO_DIR", unset = "~/piezo")


# --- 0. PACKAGES ------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(biomaRt)
  library(UCell)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(ggpubr)
  library(RColorBrewer)
  library(viridis)
})

# ============================================================================
# --- 1. CONFIGURATION -------------------------------------------------------
# ============================================================================

RDS_PATH            <- file.path(PIEZO_DIR, "data/hf_Myeloid.rds")
OUTPUT_DIR          <- file.path(PIEZO_DIR, "Supplement/human_analysis")
ANNOTATION_COL      <- "Subclustering"
MIN_CELLS_PER_DONOR <- 5
CONTROLS_ONLY       <- TRUE

# ============================================================================
# --- 2. LOAD DATA -----------------------------------------------------------
# ============================================================================

cat("Loading data...\n")
seu <- readRDS(RDS_PATH)
seu <- NormalizeData(seu)
cat(sprintf("Cells: %d | Genes: %d\n", ncol(seu), nrow(seu)))
cat("\nSubclustering counts:\n")
print(sort(table(seu@meta.data[[ANNOTATION_COL]]), decreasing = TRUE))
cat("\nAge distribution:\n");      print(sort(table(seu$Age)))
cat("\nStudy distribution:\n");    print(table(seu$Study))
cat("\nCondition2 distribution:\n"); print(sort(table(seu$Condition2), decreasing = TRUE))

# ============================================================================
# --- 3. FILTER & SUBSET -----------------------------------------------------
# ============================================================================

n_before <- ncol(seu)
seu      <- seu[, !is.na(seu@meta.data[[ANNOTATION_COL]])]
cat(sprintf("\nCells with valid %s: %d / %d\n", ANNOTATION_COL, ncol(seu), n_before))

if (CONTROLS_ONLY) {
  seu_ctrl <- seu[, seu$Condition2 == "Control"]
  cat(sprintf("Control cells retained: %d\n", ncol(seu_ctrl)))
} else {
  seu_ctrl <- seu
  cat("Using all conditions.\n")
}

# ============================================================================
# --- 4. AGE CONVERSION ------------------------------------------------------
# ============================================================================

age_midpoints <- c(
  "0-9"   =  4.5, "10-19" = 14.5, "20-29" = 24.5, "30-39" = 34.5,
  "40-49" = 44.5, "50-59" = 54.5, "60-69" = 64.5, "70-79" = 74.5,
  "80-89" = 84.5, "90-99" = 94.5
)
# unname() required: Seurat interprets named-vector names as cell barcodes
seu@meta.data$Age_numeric      <- unname(age_midpoints[as.character(seu@meta.data$Age)])
seu_ctrl@meta.data$Age_numeric <- unname(age_midpoints[as.character(seu_ctrl@meta.data$Age)])
seu_ctrl <- seu_ctrl[, !is.na(seu_ctrl$Age_numeric)]
cat(sprintf("Controls with valid age: %d\n", ncol(seu_ctrl)))
cat("Age distribution (Controls):\n"); print(table(seu_ctrl$Age_numeric))

# ============================================================================
# --- 5. GENE SIGNATURES -----------------------------------------------------
# ============================================================================

SENMAYO_GENES <- unique(c(
  "ACVR1B","ANG","ANGPT1","ANGPTL4","AREG","AXL","BEX3","BMP2",
  "BMP6","C3","CCL1","CCL13","CCL16","CCL2","CCL20","CCL24","CCL26",
  "CCL3","CCL3L1","CCL4","CCL5","CCL7","CCL8","CD55","CD9","CSF2",
  "CSF2RB","CTNNB1","CTSB","CXCL1","CXCL10","CXCL12","CXCL16",
  "CXCL2","CXCL3","CXCL8","CXCR2","DKK1","EDN1","EGF","EGFR",
  "EREG","ESM1","ETS2","FGF1","FGF2","FGF7","GDF15","GEM","GMNN",
  "HMGB1","HTRA1","ICAM1","ICAM3","IGF1","IGFBP1","IGFBP2","IGFBP3",
  "IGFBP4","IGFBP5","IGFBP6","IGFBP7","IL10","IL13","IL15","IL18",
  "IL1A","IL1B","IL2","IL32","IL6","IL6ST","IL7","INHA",
  "IQGAP2","ITGA2","ITPKA","JUN","KITLG","LCP1","MIF","MMP1","MMP10",
  "MMP12","MMP13","MMP14","MMP2","MMP3","MMP9","NAP1L4","NRG1",
  "PECAM1","PGF","PIGF","PLAT","PLAU","PLAUR","PTBP1","PTGER2",
  "PTGES","RPS6KA5","SCAMP4","SELPLG","SERPINB2","SERPINE1","SKP2",
  "STC1","TGFA","THBS1","THBS2","TIMP2","TNF","TNFRSF10C",
  "TNFRSF11B","TNFRSF1A","TNFRSF1B","TUBGCP2","VEGFA","VEGFC",
  "VGF","WNT16","WNT2"
))

ION_CHANNELS <- c(
  "PIEZO1","PIEZO2","TRPV4","TRPM4","TRPC6",
  "KCNJ2","KCNJ8","KCNK5","KCNA5","KCNIP2","KCNQ2","PKD1","PKD2"
)

# ============================================================================
# --- 6. ENSEMBL ID MAPPING (biomaRt) ----------------------------------------
# ============================================================================

cat("\nQuerying biomaRt...\n")
mart       <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
all_sym    <- unique(c("PIEZO1", ION_CHANNELS, SENMAYO_GENES))
gene_map   <- getBM(attributes = c("ensembl_gene_id","hgnc_symbol"),
                    filters = "hgnc_symbol", values = all_sym, mart = mart)
gene_map   <- gene_map[gene_map$ensembl_gene_id != "" & gene_map$hgnc_symbol != "", ]
gene_map   <- gene_map[!duplicated(gene_map$hgnc_symbol), ]

symbol_to_ensembl <- setNames(gene_map$ensembl_gene_id, gene_map$hgnc_symbol)
id_to_symbol      <- setNames(gene_map$hgnc_symbol,     gene_map$ensembl_gene_id)
genes_in_data     <- rownames(seu)

PIEZO1_ID <- symbol_to_ensembl["PIEZO1"]
if (is.na(PIEZO1_ID) || !PIEZO1_ID %in% genes_in_data)
  stop("PIEZO1 Ensembl ID not found in dataset.")
cat("PIEZO1 →", PIEZO1_ID, "\n")

CHANNEL_IDS <- symbol_to_ensembl[ION_CHANNELS]
CHANNEL_IDS <- CHANNEL_IDS[!is.na(CHANNEL_IDS) & CHANNEL_IDS %in% genes_in_data]
cat(sprintf("Ion channels found: %d / %d\n", length(CHANNEL_IDS), length(ION_CHANNELS)))
missing_ch <- setdiff(ION_CHANNELS, names(CHANNEL_IDS))
if (length(missing_ch) > 0) cat("  Missing:", paste(missing_ch, collapse = ", "), "\n")

SENMAYO_IDS      <- symbol_to_ensembl[SENMAYO_GENES]
SENMAYO_IDS      <- SENMAYO_IDS[!is.na(SENMAYO_IDS) & SENMAYO_IDS %in% genes_in_data]
channels_ensembl <- unname(CHANNEL_IDS)
senmayo_ensembl  <- unname(SENMAYO_IDS)
cat(sprintf("SenMAYO genes found: %d / %d\n", length(SENMAYO_IDS), length(SENMAYO_GENES)))

# ============================================================================
# --- 7. UCELL SCORING -------------------------------------------------------
# ============================================================================

cat("\nComputing UCell SenMAYO scores...\n")
seu <- AddModuleScore_UCell(seu, features = list(SENMAYO = senmayo_ensembl), name = "")
if (CONTROLS_ONLY) {
  seu_ctrl <- AddModuleScore_UCell(seu_ctrl,
                                   features = list(SENMAYO = senmayo_ensembl), name = "")
} else {
  seu_ctrl$SENMAYO <- seu$SENMAYO[colnames(seu_ctrl)]
}

# ============================================================================
# --- 8. PSEUDOBULK AGGREGATION ----------------------------------------------
# ============================================================================

cat("\nBuilding pseudobulk matrix (Controls only =", CONTROLS_ONLY, ")...\n")
genes_to_agg <- unique(c(PIEZO1_ID, channels_ensembl))
expr_mat     <- GetAssayData(seu_ctrl, slot = "counts")
meta         <- seu_ctrl@meta.data
pb_list      <- list()

for (ct in unique(meta[[ANNOTATION_COL]])) {
  cells_ct <- rownames(meta[!is.na(meta[[ANNOTATION_COL]]) &
                              meta[[ANNOTATION_COL]] == ct, ])
  if (length(cells_ct) < MIN_CELLS_PER_DONOR) next
  meta_ct <- meta[cells_ct, ]

  for (donor in unique(meta_ct$Donor)) {
    cells_d    <- rownames(meta_ct[meta_ct$Donor == donor, ])
    if (length(cells_d) < MIN_CELLS_PER_DONOR) next
    donor_meta <- meta_ct[meta_ct$Donor == donor, ]
    gene_means <- rowMeans(expr_mat[genes_to_agg, cells_d, drop = FALSE])

    pb_list[[length(pb_list) + 1]] <- data.frame(
      CellType    = ct,
      Donor       = donor,
      Age_numeric = donor_meta$Age_numeric[1],
      Age_bin     = as.character(donor_meta$Age[1]),
      Study       = donor_meta$Study[1],
      Sex         = donor_meta$Sex[1],
      Condition   = donor_meta$Condition2[1],
      SENMAYO     = mean(donor_meta$SENMAYO, na.rm = TRUE),
      n_cells     = length(cells_d),
      t(gene_means),
      stringsAsFactors = FALSE, check.names = FALSE
    )
  }
}

pb_data <- do.call(rbind, pb_list)

rename_map  <- c(setNames(names(CHANNEL_IDS), unname(CHANNEL_IDS)),
                 setNames("PIEZO1", PIEZO1_ID))
colnames(pb_data) <- ifelse(colnames(pb_data) %in% names(rename_map),
                            rename_map[colnames(pb_data)], colnames(pb_data))
pb_data      <- pb_data[!is.na(pb_data$PIEZO1) & !is.na(pb_data$Age_numeric), ]
channels_sym <- intersect(names(CHANNEL_IDS), colnames(pb_data))
cat(sprintf("Pseudobulk: %d donor × cell-type observations\n", nrow(pb_data)))
cat("Age range:", range(pb_data$Age_numeric, na.rm = TRUE), "\n")

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── Age group variables ──────────────────────────────────────────────────────
# Three groups (2A)
pb_data$Age_group3 <- cut(
  pb_data$Age_numeric,
  breaks = c(0, 44.9, 59.9, 120),
  labels = c("Young (≤44)", "Middle (45-59)", "Old (≥60)")
)
pb_data$Age_group3 <- factor(pb_data$Age_group3,
                              levels = c("Young (≤44)", "Middle (45-59)", "Old (≥60)"))


cat("Three-group distribution:\n"); print(table(pb_data$Age_group3))

# ============================================================================
# PRISM-READY DATA EXPORTS
# ============================================================================

cat("\n--- Exporting Prism-ready CSVs ---\n")

# Helper: reshape to wide format for Prism (one column per group per cell type,
# rows = observations, unequal n padded with NA)
to_prism_wide <- function(df, group_col, value_col = "PIEZO1") {
  ct_list <- sort(unique(df$CellType))
  grp_list <- levels(df[[group_col]])
  out <- data.frame()
  for (ct in ct_list) {
    sub <- df[df$CellType == ct, ]
    cols <- lapply(grp_list, function(g) {
      v <- sub[[value_col]][sub[[group_col]] == g]
      v[!is.na(v)]
    })
    max_n <- max(sapply(cols, length))
    cols_padded <- lapply(cols, function(v) c(v, rep(NA, max_n - length(v))))
    chunk <- as.data.frame(cols_padded)
    colnames(chunk) <- paste0(gsub("[^A-Za-z0-9]", "_", ct), "__", grp_list)
    if (nrow(out) == 0) {
      out <- chunk
    } else {
      max_rows <- max(nrow(out), nrow(chunk))
      pad_df <- function(d, n) {
        rbind(d, as.data.frame(matrix(NA, n - nrow(d), ncol(d),
                                      dimnames = list(NULL, colnames(d)))))
      }
      out   <- pad_df(out, max_rows)
      chunk <- pad_df(chunk, max_rows)
      out   <- cbind(out, chunk)
    }
  }
  out
}

# Long-format exports — base R subsetting avoids dplyr::select / AnnotationDbi conflict
keep_3 <- c("Donor","CellType","Study","Age_numeric","Age_bin","Age_group3","PIEZO1", "Condition", "Sex")

prism_3grp_long <- pb_data[!is.na(pb_data$Age_group3), keep_3]
prism_3grp_long <- prism_3grp_long[order(prism_3grp_long$CellType,
                                          prism_3grp_long$Age_group3,
                                          prism_3grp_long$Donor), ]
openxlsx::write.xlsx(prism_3grp_long, asTable = T,
          file.path(OUTPUT_DIR, "prism_three_groups_long.xlsx"), rowNames = FALSE)

# Wide-format exports (classic Prism column-per-group layout)
prism_3grp_wide <- to_prism_wide(
  pb_data[!is.na(pb_data$Age_group3), ], "Age_group3")
openxlsx::write.xlsx(prism_3grp_wide, asTable = T,
          file.path(OUTPUT_DIR, "prism_three_groups_wide.xlsx"), rowNames = FALSE)
