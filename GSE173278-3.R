# ============================================================
# GBM MYELOID FINAL ANNOTATION PIPELINE
# FINAL VERSION: T21
#
# 1. Reload clean myeloid object
# 2. Define SenMayo-independent lineage signatures
# 3. UCell scoring
# 4. Calculate lineage margins
# 5. Calculate canonical-marker support
# 6. Apply FIXED T21 thresholds
# 7. Hierarchical lineage assignment
# 8. Figure 13: T21 gating
# 9. Figure 14: marker profile
# 10. Figure 15: SenMayo comparison
#
# Output:
# D:/衰老2V2重做
#
# Final RDS:
# D:/衰老2V2重做/RDS/
# GBM2v2_myeloid_FINAL_T21_annotation.rds
# ============================================================


# ============================================================
# 0. Packages
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(UCell)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

set.seed(123)

base_dir <- "D:/衰老2V2重做"
rds_dir  <- file.path(base_dir, "RDS")

dir.create(
  rds_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 1. Reload myeloid object
#
# Prefer the clean Harmony object.
# Older annotated objects are only fallbacks.
# ============================================================

candidate_rds <- c(
  file.path(
    rds_dir,
    "GBM2v2_myeloid_clean_Harmony_PC20_res0.3.rds"
  ),
  file.path(
    rds_dir,
    "GBM2v2_myeloid_clean_Harmony.rds"
  ),
  file.path(
    rds_dir,
    "GBM2v2_myeloid_final_lineage_annotated.rds"
  ),
  file.path(
    rds_dir,
    "GBM2v2_myeloid_redefined_noSen_overlap.rds"
  )
)

existing_rds <- candidate_rds[
  file.exists(candidate_rds)
]

if (length(existing_rds) == 0) {
  stop(
    paste0(
      "Cannot find a myeloid RDS in:\n",
      paste(candidate_rds, collapse = "\n")
    )
  )
}

input_rds <- existing_rds[1]

myeloid_clean <- readRDS(input_rds)

DefaultAssay(myeloid_clean) <- "RNA"

cat("\n============================================\n")
cat("INPUT OBJECT\n")
cat("============================================\n")

cat(
  "Loaded:\n",
  input_rds,
  "\n\n",
  sep = ""
)

cat(
  "Total clean myeloid cells = ",
  ncol(myeloid_clean),
  "\n",
  sep = ""
)


# ============================================================
# 2. Check SenMayo score already exists
#
# SenMayo is NOT used below for classification.
# It is only used AFTER final T21 identity is frozen.
# ============================================================

if (!"SenMayo_AUCell" %in% colnames(myeloid_clean@meta.data)) {
  stop(
    paste0(
      "SenMayo_AUCell is not present in metadata.\n",
      "Please use the clean myeloid object containing ",
      "the previously calculated SenMayo AUCell score."
    )
  )
}


# ============================================================
# 3. SenMayo125 gene list
#
# Used ONLY for overlap checking.
# ============================================================

senmayo125_genes <- c(
  "ACVR1B","ANG","ANGPT1","ANGPTL4","AREG","AXL",
  "BEX3","BMP2","BMP6","C3","CCL1","CCL13",
  "CCL16","CCL2","CCL20","CCL24","CCL26","CCL3",
  "CCL3L1","CCL4","CCL5","CCL7","CCL8","CD55",
  "CD9","CSF1","CSF2","CSF2RB","CST4","CTNNB1",
  "CTSB","CXCL1","CXCL10","CXCL12","CXCL16","CXCL2",
  "CXCL3","CXCL8","CXCR2","DKK1","EDN1","EGF",
  "EGFR","EREG","ESM1","ETS2","FAS","FGF1",
  "FGF2","FGF7","GDF15","GEM","GMFG","HGF",
  "HMGB1","ICAM1","ICAM3","IGF1","IGFBP1","IGFBP2",
  "IGFBP3","IGFBP4","IGFBP5","IGFBP6","IGFBP7",
  "IL10","IL13","IL15","IL18","IL1A","IL1B",
  "IL2","IL32","IL6","IL6ST","IL7","INHA",
  "IQGAP2","ITGA2","ITPKA","JUN","KITLG","LCP1",
  "MIF","MMP1","MMP10","MMP12","MMP13","MMP14",
  "MMP2","MMP3","MMP9","NAP1L4","NRG1","PAPPA",
  "PECAM1","PGF","PIGF","PLAT","PLAU","PLAUR",
  "PTBP1","PTGER2","PTGES","RPS6KA5","SCAMP4",
  "SELPLG","SEMA3F","SERPINB4","SERPINE1","SERPINE2",
  "SPP1","SPX","TIMP2","TNF","TNFRSF10C",
  "TNFRSF11B","TNFRSF1A","TNFRSF1B","TUBGCP2",
  "VEGFA","VEGFC","VGF","WNT16","WNT2"
)


# ============================================================
# 4. FINAL lineage UCell signatures
#
# ZERO overlap with SenMayo125
#
# IMPORTANT:
# Keep these gene sets unchanged if using T21 thresholds.
# ============================================================

lineage_signatures_T21 <- list(
  
  Microglia_ID_noSen = c(
    "P2RY12",
    "TMEM119",
    "CX3CR1",
    "GPR34",
    "SALL1",
    "HEXB",
    "OLFML3",
    "SIGLEC8",
    "BIN1",
    "TGFBR1"
  ),
  
  Macrophage_ID_noSen = c(
    "CD68",
    "CD163",
    "MRC1",
    "MSR1",
    "C1QA",
    "C1QB",
    "C1QC",
    "APOE",
    "TREM2",
    "LPL",
    "GPNMB",
    "LGALS3",
    "CTSD",
    "FCGR3A"
  ),
  
  Monocyte_ID_noSen = c(
    "FCN1",
    "S100A8",
    "S100A9",
    "VCAN",
    "TREM1",
    "CTSS",
    "LYZ",
    "SELL",
    "CCR2",
    "MNDA",
    "CLEC12A"
  ),
  
  DC_ID_noSen = c(
    "CD1C",
    "FCER1A",
    "CLEC10A",
    "CD1E",
    "CLEC4A"
  )
)


# ============================================================
# 5. HARD CHECK:
# lineage signatures must have ZERO overlap with SenMayo
# ============================================================

cat("\n============================================\n")
cat("LINEAGE vs SenMayo OVERLAP CHECK\n")
cat("============================================\n")

for (nm in names(lineage_signatures_T21)) {
  
  ov <- intersect(
    lineage_signatures_T21[[nm]],
    senmayo125_genes
  )
  
  cat(
    nm,
    ": overlap n = ",
    length(ov),
    sep = ""
  )
  
  if (length(ov) > 0) {
    cat(
      " | ",
      paste(ov, collapse = ", ")
    )
  }
  
  cat("\n")
}


all_overlap <- unique(
  unlist(
    lapply(
      lineage_signatures_T21,
      function(x) {
        intersect(
          x,
          senmayo125_genes
        )
      }
    )
  )
)

if (length(all_overlap) > 0) {
  stop(
    paste0(
      "STOP: lineage gene sets overlap SenMayo: ",
      paste(all_overlap, collapse = ", ")
    )
  )
}

cat("\nSUCCESS: ZERO lineage genes overlap SenMayo125.\n")


# ============================================================
# 6. Keep only genes present in object
# ============================================================

for (nm in names(lineage_signatures_T21)) {
  
  genes_input <- lineage_signatures_T21[[nm]]
  
  genes_present <- intersect(
    genes_input,
    rownames(myeloid_clean)
  )
  
  genes_missing <- setdiff(
    genes_input,
    rownames(myeloid_clean)
  )
  
  lineage_signatures_T21[[nm]] <- genes_present
  
  cat("\n", nm, "\n", sep = "")
  cat("Input   =", length(genes_input), "\n")
  cat("Present =", length(genes_present), "\n")
  
  if (length(genes_missing) > 0) {
    cat(
      "Missing = ",
      paste(genes_missing, collapse = ", "),
      "\n",
      sep = ""
    )
  }
}


# ============================================================
# 7. Remove old UCell columns with identical signature names
#
# Makes the script safe to rerun.
# ============================================================

old_ucell_cols <- c(
  "Microglia_ID_noSen",
  "Macrophage_ID_noSen",
  "Monocyte_ID_noSen",
  "DC_ID_noSen",
  "Microglia_ID_noSen_UCell",
  "Macrophage_ID_noSen_UCell",
  "Monocyte_ID_noSen_UCell",
  "DC_ID_noSen_UCell"
)

old_ucell_cols <- intersect(
  old_ucell_cols,
  colnames(myeloid_clean@meta.data)
)

if (length(old_ucell_cols) > 0) {
  myeloid_clean@meta.data[, old_ucell_cols] <- NULL
}


# ============================================================
# 8. Run FINAL UCell scoring
# ============================================================

myeloid_clean <- AddModuleScore_UCell(
  myeloid_clean,
  features = lineage_signatures_T21,
  assay = "RNA",
  name = NULL
)


# ============================================================
# 9. Identify generated UCell columns
# ============================================================

find_ucell_col <- function(object, base_name) {
  
  md_names <- colnames(object@meta.data)
  
  possible_names <- c(
    base_name,
    paste0(base_name, "_UCell")
  )
  
  hit <- possible_names[
    possible_names %in% md_names
  ]
  
  if (length(hit) == 0) {
    stop(
      paste0(
        "Cannot find UCell score for ",
        base_name
      )
    )
  }
  
  return(hit[1])
}


micro_col <- find_ucell_col(
  myeloid_clean,
  "Microglia_ID_noSen"
)

mac_col <- find_ucell_col(
  myeloid_clean,
  "Macrophage_ID_noSen"
)

mono_col <- find_ucell_col(
  myeloid_clean,
  "Monocyte_ID_noSen"
)

dc_col <- find_ucell_col(
  myeloid_clean,
  "DC_ID_noSen"
)


cat("\n============================================\n")
cat("UCell columns generated\n")
cat("============================================\n")

cat("Microglia =", micro_col, "\n")
cat("Macrophage =", mac_col, "\n")
cat("Monocyte =", mono_col, "\n")
cat("DC =", dc_col, "\n")


# ============================================================
# 10. Copy scores to permanent, stable column names
#
# IMPORTANT:
# Keep [[...]] access on ONE LINE.
# ============================================================

myeloid_clean$Microglia_noSen_UCell <- myeloid_clean@meta.data[[micro_col]]

myeloid_clean$Macrophage_noSen_UCell <- myeloid_clean@meta.data[[mac_col]]

myeloid_clean$Monocyte_noSen_UCell <- myeloid_clean@meta.data[[mono_col]]

myeloid_clean$DC_noSen_UCell <- myeloid_clean@meta.data[[dc_col]]


# ============================================================
# 11. Calculate score margins
# ============================================================

myeloid_clean$Micro_vs_Mono_noSen <-
  myeloid_clean$Microglia_noSen_UCell -
  myeloid_clean$Monocyte_noSen_UCell


myeloid_clean$Mac_vs_Mono_noSen <-
  myeloid_clean$Macrophage_noSen_UCell -
  myeloid_clean$Monocyte_noSen_UCell


myeloid_clean$Mac_vs_DC_noSen <-
  myeloid_clean$Macrophage_noSen_UCell -
  myeloid_clean$DC_noSen_UCell


# ============================================================
# 12. Core markers used for marker-support requirement
#
# T21 requires >= 2 core markers.
#
# These also have ZERO overlap with SenMayo125.
# ============================================================

core_marker_list_T21 <- list(
  
  Microglia = c(
    "P2RY12",
    "TMEM119",
    "GPR34",
    "CX3CR1"
  ),
  
  Macrophage = c(
    "C1QA",
    "C1QB",
    "C1QC",
    "CD68",
    "TREM2",
    "APOE"
  ),
  
  Monocyte = c(
    "FCN1",
    "S100A8",
    "S100A9",
    "TREM1",
    "VCAN"
  ),
  
  DC = c(
    "CD1C",
    "FCER1A",
    "CLEC10A",
    "CD1E",
    "CLEC4A"
  )
)


# ============================================================
# 13. Check core marker overlap with SenMayo
# ============================================================

core_overlap <- intersect(
  unique(unlist(core_marker_list_T21)),
  senmayo125_genes
)

if (length(core_overlap) > 0) {
  stop(
    paste0(
      "Core markers overlap SenMayo: ",
      paste(core_overlap, collapse = ", ")
    )
  )
}

cat("\nCore marker support genes also have ZERO SenMayo overlap.\n")


# ============================================================
# 14. Fetch normalized marker expression
# ============================================================

all_core_genes <- unique(
  unlist(core_marker_list_T21)
)

all_core_genes <- intersect(
  all_core_genes,
  rownames(myeloid_clean)
)

core_expr <- FetchData(
  myeloid_clean,
  vars = all_core_genes,
  layer = "data"
)


# ============================================================
# 15. Function: number of detected core markers per cell
# ============================================================

count_marker_support <- function(gene_vector) {
  
  present_genes <- intersect(
    gene_vector,
    colnames(core_expr)
  )
  
  if (length(present_genes) == 0) {
    return(
      rep(
        0,
        nrow(core_expr)
      )
    )
  }
  
  rowSums(
    core_expr[, present_genes, drop = FALSE] > 0
  )
}


# ============================================================
# 16. Marker-support numbers
# ============================================================

myeloid_clean$Micro_support_n <- count_marker_support(
  core_marker_list_T21$Microglia
)

myeloid_clean$Mac_support_n <- count_marker_support(
  core_marker_list_T21$Macrophage
)

myeloid_clean$Mono_support_n <- count_marker_support(
  core_marker_list_T21$Monocyte
)

myeloid_clean$DC_support_n <- count_marker_support(
  core_marker_list_T21$DC
)


# ============================================================
# 17. FIXED T21 THRESHOLDS
#
# THIS IS THE FINAL STANDARD.
# ============================================================

T21_MICRO_SCORE   <- 0.230
T21_MICRO_MARGIN  <- 0.035
T21_MICRO_MARKERS <- 2


T21_MAC_SCORE       <- 0.470
T21_MAC_MONO_MARGIN <- 0.200
T21_MAC_DC_MARGIN   <- 0.220
T21_MAC_MARKERS     <- 2


T21_MONO_SCORE      <- 0.280
T21_MONO_MARGIN_MAX <- 0.180
T21_MONO_MARKERS    <- 2


T21_DC_SCORE      <- 0.150
T21_DC_MARGIN_MAX <- 0.050
T21_DC_MARKERS    <- 2


cat("\n============================================\n")
cat("FINAL FIXED METHOD = T21\n")
cat("============================================\n")

cat(
  "\nMicroglia_like\n",
  "Microglia UCell >= 0.230\n",
  "Microglia-Monocyte margin >= 0.035\n",
  "Core markers >= 2\n",
  sep = ""
)

cat(
  "\nMacrophage_like\n",
  "Macrophage UCell >= 0.470\n",
  "Macrophage-Monocyte margin >= 0.200\n",
  "Macrophage-DC margin >= 0.220\n",
  "Core markers >= 2\n",
  sep = ""
)

cat(
  "\nMonocyte_like\n",
  "Monocyte UCell >= 0.280\n",
  "Macrophage-Monocyte margin <= 0.180\n",
  "Core markers >= 2\n",
  sep = ""
)

cat(
  "\nDC_like\n",
  "DC UCell >= 0.150\n",
  "Macrophage-DC margin <= 0.050\n",
  "Core markers >= 2\n",
  sep = ""
)


# ============================================================
# 18. Generate T21 candidate flags
# ============================================================

candidate_micro_T21 <-
  myeloid_clean$Microglia_noSen_UCell >= T21_MICRO_SCORE &
  myeloid_clean$Micro_vs_Mono_noSen >= T21_MICRO_MARGIN &
  myeloid_clean$Micro_support_n >= T21_MICRO_MARKERS


candidate_mac_T21 <-
  myeloid_clean$Macrophage_noSen_UCell >= T21_MAC_SCORE &
  myeloid_clean$Mac_vs_Mono_noSen >= T21_MAC_MONO_MARGIN &
  myeloid_clean$Mac_vs_DC_noSen >= T21_MAC_DC_MARGIN &
  myeloid_clean$Mac_support_n >= T21_MAC_MARKERS


candidate_mono_T21 <-
  myeloid_clean$Monocyte_noSen_UCell >= T21_MONO_SCORE &
  myeloid_clean$Mac_vs_Mono_noSen <= T21_MONO_MARGIN_MAX &
  myeloid_clean$Mono_support_n >= T21_MONO_MARKERS


candidate_dc_T21 <-
  myeloid_clean$DC_noSen_UCell >= T21_DC_SCORE &
  myeloid_clean$Mac_vs_DC_noSen <= T21_DC_MARGIN_MAX &
  myeloid_clean$DC_support_n >= T21_DC_MARKERS


# ============================================================
# 19. Print candidate overlaps
# ============================================================

candidate_matrix_T21 <- cbind(
  Microglia = candidate_micro_T21,
  Macrophage = candidate_mac_T21,
  Monocyte = candidate_mono_T21,
  DC = candidate_dc_T21
)

cat("\n============================================\n")
cat("T21 CANDIDATE COUNTS BEFORE HIERARCHY\n")
cat("============================================\n")

print(
  colSums(candidate_matrix_T21)
)

cat("\nNumber of candidate identities per cell:\n")

print(
  table(
    rowSums(candidate_matrix_T21)
  )
)


# ============================================================
# 20. FINAL hierarchical assignment
#
# Fixed hierarchy:
#
# DC
# >
# Microglia
# >
# Monocyte
# >
# Macrophage
# >
# Ambiguous
# ============================================================

myeloid_clean$myeloid_lineage_T21 <- "Ambiguous_transition"


# DC first
myeloid_clean$myeloid_lineage_T21[
  candidate_dc_T21
] <- "DC_like"


# Microglia second
myeloid_clean$myeloid_lineage_T21[
  candidate_micro_T21 &
    myeloid_clean$myeloid_lineage_T21 == "Ambiguous_transition"
] <- "Microglia_like"


# Monocyte third
myeloid_clean$myeloid_lineage_T21[
  candidate_mono_T21 &
    myeloid_clean$myeloid_lineage_T21 == "Ambiguous_transition"
] <- "Monocyte_like"


# Macrophage last
myeloid_clean$myeloid_lineage_T21[
  candidate_mac_T21 &
    myeloid_clean$myeloid_lineage_T21 == "Ambiguous_transition"
] <- "Macrophage_like"


# ============================================================
# 21. Factor order
# ============================================================

lineage_levels <- c(
  "Macrophage_like",
  "Microglia_like",
  "Monocyte_like",
  "DC_like",
  "Ambiguous_transition"
)

myeloid_clean$myeloid_lineage_T21 <- factor(
  myeloid_clean$myeloid_lineage_T21,
  levels = lineage_levels
)


# Also create a permanent generic final column
myeloid_clean$myeloid_lineage_final <- myeloid_clean$myeloid_lineage_T21


# ============================================================
# 22. Final counts
# ============================================================

final_counts <- table(
  myeloid_clean$myeloid_lineage_T21
)

final_pct <- prop.table(
  final_counts
) * 100


cat("\n============================================\n")
cat("FINAL T21 CLASSIFICATION\n")
cat("============================================\n")

print(final_counts)

cat("\nPercentages:\n")

print(
  round(
    final_pct,
    2
  )
)

cat(
  "\nAnnotated fraction = ",
  round(
    100 - final_pct["Ambiguous_transition"],
    2
  ),
  "%\n",
  sep = ""
)


cat("\n============================================\n")
cat("T21 LINEAGE x SAMPLE\n")
cat("============================================\n")

print(
  table(
    myeloid_clean$myeloid_lineage_T21,
    myeloid_clean$sample_id
  )
)


# ============================================================
# 23. Store the exact FINAL method inside the Seurat object
#
# This means the RDS itself remembers:
# - gene sets
# - core markers
# - thresholds
# - hierarchy
# ============================================================

myeloid_clean@misc$T21_myeloid_annotation <- list(
  
  version = "T21_FINAL_no_SenMayo_overlap",
  
  lineage_signatures = lineage_signatures_T21,
  
  core_markers = core_marker_list_T21,
  
  thresholds = list(
    
    Microglia = list(
      score_min = T21_MICRO_SCORE,
      Micro_vs_Mono_min = T21_MICRO_MARGIN,
      core_marker_min = T21_MICRO_MARKERS
    ),
    
    Macrophage = list(
      score_min = T21_MAC_SCORE,
      Mac_vs_Mono_min = T21_MAC_MONO_MARGIN,
      Mac_vs_DC_min = T21_MAC_DC_MARGIN,
      core_marker_min = T21_MAC_MARKERS
    ),
    
    Monocyte = list(
      score_min = T21_MONO_SCORE,
      Mac_vs_Mono_max = T21_MONO_MARGIN_MAX,
      core_marker_min = T21_MONO_MARKERS
    ),
    
    DC = list(
      score_min = T21_DC_SCORE,
      Mac_vs_DC_max = T21_DC_MARGIN_MAX,
      core_marker_min = T21_DC_MARKERS
    )
  ),
  
  hierarchy = c(
    "DC",
    "Microglia",
    "Monocyte",
    "Macrophage",
    "Ambiguous"
  )
)


# ============================================================
# 24. Save FINAL T21 object NOW
#
# Classification has been fixed before SenMayo comparison.
# ============================================================

final_rds <- file.path(
  rds_dir,
  "GBM2v2_myeloid_FINAL_T21_annotation.rds"
)

saveRDS(
  myeloid_clean,
  final_rds
)

cat("\n============================================\n")
cat("FINAL T21 RDS SAVED\n")
cat("============================================\n")

cat(
  final_rds,
  "\n"
)


# ============================================================
# 25. Colors
# ============================================================

lineage_cols <- c(
  "Macrophage_like" = "#D95F5F",
  "Microglia_like" = "#4DBBD5",
  "Monocyte_like" = "#E6AB02",
  "DC_like" = "#66A61E",
  "Ambiguous_transition" = "#D0D0D0"
)


# ============================================================
# 26. Prepare Figure 13 dataframe
# ============================================================

plot_df <- myeloid_clean@meta.data %>%
  as.data.frame()


highlight_target <- function(df, target) {
  
  df %>%
    mutate(
      highlight = ifelse(
        myeloid_lineage_T21 == target,
        target,
        "Other myeloid"
      )
    ) %>%
    arrange(
      highlight != "Other myeloid"
    )
}


gate_cols <- c(
  "Macrophage_like" = "#D95F5F",
  "Microglia_like" = "#4DBBD5",
  "Monocyte_like" = "#E6AB02",
  "DC_like" = "#66A61E",
  "Other myeloid" = "#D9D9D9"
)


gate_theme <- theme_classic(
  base_size = 11
) +
  theme(
    legend.position = "none",
    plot.title = element_text(
      face = "bold",
      size = 13,
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      size = 8.5,
      hjust = 0.5
    ),
    axis.title = element_text(
      face = "bold",
      size = 10
    ),
    axis.text = element_text(
      color = "black"
    )
  )


# ============================================================
# 27. FIGURE 13A - Microglia
# ============================================================

df_micro <- highlight_target(
  plot_df,
  "Microglia_like"
)

p13A <- ggplot(
  df_micro,
  aes(
    x = Microglia_noSen_UCell,
    y = Micro_vs_Mono_noSen,
    color = highlight
  )
) +
  geom_point(
    size = 1.1,
    alpha = 0.72
  ) +
  geom_vline(
    xintercept = T21_MICRO_SCORE,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_hline(
    yintercept = T21_MICRO_MARGIN,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  scale_color_manual(
    values = gate_cols
  ) +
  labs(
    title = "A  Microglia",
    subtitle = "UCell >= 0.230; Micro-Mono >= 0.035; markers >= 2",
    x = "Microglia identity UCell",
    y = "Microglia - Monocyte margin"
  ) +
  gate_theme


# ============================================================
# 28. FIGURE 13B - Monocyte
# ============================================================

df_mono <- highlight_target(
  plot_df,
  "Monocyte_like"
)

p13B <- ggplot(
  df_mono,
  aes(
    x = Monocyte_noSen_UCell,
    y = Mac_vs_Mono_noSen,
    color = highlight
  )
) +
  geom_point(
    size = 1.1,
    alpha = 0.72
  ) +
  geom_vline(
    xintercept = T21_MONO_SCORE,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_hline(
    yintercept = T21_MONO_MARGIN_MAX,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  scale_color_manual(
    values = gate_cols
  ) +
  labs(
    title = "B  Monocyte",
    subtitle = "UCell >= 0.280; Mac-Mono <= 0.180; markers >= 2",
    x = "Monocyte identity UCell",
    y = "Macrophage - Monocyte margin"
  ) +
  gate_theme


# ============================================================
# 29. FIGURE 13C - DC
# ============================================================

df_dc <- highlight_target(
  plot_df,
  "DC_like"
)

p13C <- ggplot(
  df_dc,
  aes(
    x = DC_noSen_UCell,
    y = Mac_vs_DC_noSen,
    color = highlight
  )
) +
  geom_point(
    size = 1.1,
    alpha = 0.72
  ) +
  geom_vline(
    xintercept = T21_DC_SCORE,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_hline(
    yintercept = T21_DC_MARGIN_MAX,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  scale_color_manual(
    values = gate_cols
  ) +
  labs(
    title = "C  Dendritic cell",
    subtitle = "UCell >= 0.150; Mac-DC <= 0.050; markers >= 2",
    x = "DC identity UCell",
    y = "Macrophage - DC margin"
  ) +
  gate_theme


# ============================================================
# 30. FIGURE 13D - Macrophage/TAM
# ============================================================

df_mac <- highlight_target(
  plot_df,
  "Macrophage_like"
)

p13D <- ggplot(
  df_mac,
  aes(
    x = Macrophage_noSen_UCell,
    y = Mac_vs_Mono_noSen,
    color = highlight
  )
) +
  geom_point(
    size = 1.1,
    alpha = 0.72
  ) +
  geom_vline(
    xintercept = T21_MAC_SCORE,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_hline(
    yintercept = T21_MAC_MONO_MARGIN,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  scale_color_manual(
    values = gate_cols
  ) +
  labs(
    title = "D  Macrophage / TAM",
    subtitle = "UCell >= 0.470; Mac-Mono >= 0.200; Mac-DC >= 0.220; markers >= 2",
    x = "Macrophage identity UCell",
    y = "Macrophage - Monocyte margin"
  ) +
  gate_theme


# ============================================================
# 31. Combine + save Figure 13
# ============================================================

p13 <- (
  p13A +
    p13B +
    p13C +
    p13D
) +
  plot_layout(
    ncol = 2
  ) +
  plot_annotation(
    title = "T21 UCell-based classification of GBM myeloid cells",
    subtitle = paste0(
      "Lineage signatures have zero overlap with SenMayo125; ",
      "fixed T21 thresholds were used"
    ),
    theme = theme(
      plot.title = element_text(
        size = 18,
        face = "bold",
        hjust = 0.5
      ),
      plot.subtitle = element_text(
        size = 10,
        hjust = 0.5
      )
    )
  )


print(p13)


ggsave(
  filename = file.path(
    base_dir,
    "13_Myeloid_T21_UCell_lineage_gating.pdf"
  ),
  plot = p13,
  device = "pdf",
  width = 11,
  height = 8.5
)


# ============================================================
# 32. FIGURE 14 - canonical marker profile
# ============================================================

validation_markers <- list(
  
  "Microglia" = c(
    "P2RY12",
    "TMEM119",
    "CX3CR1",
    "GPR34"
  ),
  
  "Macrophage / TAM" = c(
    "C1QA",
    "C1QB",
    "C1QC",
    "CD68",
    "TREM2",
    "APOE"
  ),
  
  "Monocyte" = c(
    "FCN1",
    "S100A8",
    "S100A9",
    "TREM1",
    "VCAN"
  ),
  
  "DC" = c(
    "CD1C",
    "FCER1A",
    "CLEC10A",
    "CD1E",
    "CLEC4A"
  )
)


validation_markers <- lapply(
  validation_markers,
  function(x) {
    intersect(
      x,
      rownames(myeloid_clean)
    )
  }
)


p14 <- DotPlot(
  myeloid_clean,
  features = validation_markers,
  group.by = "myeloid_lineage_T21",
  assay = "RNA",
  dot.scale = 7
) +
  RotatedAxis() +
  labs(
    title = "Canonical marker profile of T21-defined myeloid lineages",
    x = NULL,
    y = NULL
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    plot.title = element_text(
      size = 17,
      face = "bold",
      hjust = 0.5
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      color = "black"
    ),
    axis.text.y = element_text(
      color = "black"
    )
  )


print(p14)


ggsave(
  filename = file.path(
    base_dir,
    "14_Myeloid_T21_marker_validation.pdf"
  ),
  plot = p14,
  device = "pdf",
  width = 12,
  height = 5.5
)


# ============================================================
# 33. SenMayo analysis begins ONLY NOW
#
# Exclude ambiguous cells.
# ============================================================

four_lineages <- c(
  "Macrophage_like",
  "Microglia_like",
  "Monocyte_like",
  "DC_like"
)


sen_df <- myeloid_clean@meta.data %>%
  as.data.frame() %>%
  filter(
    myeloid_lineage_T21 %in% four_lineages
  ) %>%
  mutate(
    lineage = factor(
      myeloid_lineage_T21,
      levels = four_lineages
    )
  )


# ============================================================
# 34. SenMayo summary
# ============================================================

sen_summary <- sen_df %>%
  group_by(
    lineage
  ) %>%
  summarise(
    n = n(),
    mean = mean(
      SenMayo_AUCell,
      na.rm = TRUE
    ),
    median = median(
      SenMayo_AUCell,
      na.rm = TRUE
    ),
    q25 = as.numeric(
      quantile(
        SenMayo_AUCell,
        0.25,
        na.rm = TRUE
      )
    ),
    q75 = as.numeric(
      quantile(
        SenMayo_AUCell,
        0.75,
        na.rm = TRUE
      )
    ),
    .groups = "drop"
  )


cat("\n============================================\n")
cat("FINAL T21 SenMayo SUMMARY\n")
cat("============================================\n")

print(
  sen_summary
)


# ============================================================
# 35. Global Kruskal-Wallis
# ============================================================

sen_kw <- kruskal.test(
  SenMayo_AUCell ~ lineage,
  data = sen_df
)


cat("\n============================================\n")
cat("GLOBAL KRUSKAL-WALLIS\n")
cat("============================================\n")

print(
  sen_kw
)


# ============================================================
# 36. Macrophage vs each other lineage
#
# Three comparisons ONLY:
#
# Mac vs Microglia
# Mac vs Monocyte
# Mac vs DC
#
# Wilcoxon rank-sum + BH correction
# ============================================================

other_lineages <- c(
  "Microglia_like",
  "Monocyte_like",
  "DC_like"
)


mac_values <- sen_df$SenMayo_AUCell[
  sen_df$lineage == "Macrophage_like"
]


pairwise_mac <- lapply(
  other_lineages,
  function(g) {
    
    other_values <- sen_df$SenMayo_AUCell[
      sen_df$lineage == g
    ]
    
    test_result <- wilcox.test(
      mac_values,
      other_values,
      exact = FALSE
    )
    
    data.frame(
      group1 = "Macrophage_like",
      group2 = g,
      n_Macrophage = length(mac_values),
      n_other = length(other_values),
      mean_Macrophage = mean(
        mac_values,
        na.rm = TRUE
      ),
      mean_other = mean(
        other_values,
        na.rm = TRUE
      ),
      delta_Mac_minus_other =
        mean(
          mac_values,
          na.rm = TRUE
        ) -
        mean(
          other_values,
          na.rm = TRUE
        ),
      p_value = test_result$p.value
    )
  }
) %>%
  bind_rows()


pairwise_mac$p_adj_BH <- p.adjust(
  pairwise_mac$p_value,
  method = "BH"
)


# ============================================================
# 37. P -> significance stars
# ============================================================

pairwise_mac$significance <- case_when(
  pairwise_mac$p_adj_BH < 0.0001 ~ "****",
  pairwise_mac$p_adj_BH < 0.001  ~ "***",
  pairwise_mac$p_adj_BH < 0.01   ~ "**",
  pairwise_mac$p_adj_BH < 0.05   ~ "*",
  TRUE                            ~ "ns"
)


cat("\n============================================\n")
cat("MACROPHAGE vs OTHER LINEAGES\n")
cat("Cell-level Wilcoxon + BH correction\n")
cat("============================================\n")

print(
  pairwise_mac,
  row.names = FALSE
)


# ============================================================
# 38. Sample-level SenMayo means
#
# Used as biological-sample points in Figure 15.
# ============================================================

sample_sen <- sen_df %>%
  group_by(
    sample_id,
    lineage
  ) %>%
  summarise(
    n_cells = n(),
    mean_SenMayo = mean(
      SenMayo_AUCell,
      na.rm = TRUE
    ),
    .groups = "drop"
  )


cat("\n============================================\n")
cat("SAMPLE-LEVEL SenMayo MEANS\n")
cat("============================================\n")

print(
  sample_sen
)


# ============================================================
# 39. Labels for Figure 15
# ============================================================

lineage_n <- table(
  sen_df$lineage
)


lineage_labels <- c(
  
  "Macrophage_like" = paste0(
    "Macrophage\n(n=",
    lineage_n["Macrophage_like"],
    ")"
  ),
  
  "Microglia_like" = paste0(
    "Microglia\n(n=",
    lineage_n["Microglia_like"],
    ")"
  ),
  
  "Monocyte_like" = paste0(
    "Monocyte\n(n=",
    lineage_n["Monocyte_like"],
    ")"
  ),
  
  "DC_like" = paste0(
    "DC\n(n=",
    lineage_n["DC_like"],
    ")"
  )
)


# ============================================================
# 40. Statistical annotation positions
# ============================================================

y_min <- min(
  sen_df$SenMayo_AUCell,
  na.rm = TRUE
)

y_max <- max(
  sen_df$SenMayo_AUCell,
  na.rm = TRUE
)

y_span <- y_max - y_min

if (y_span == 0) {
  y_span <- 0.01
}


annotation_df <- data.frame(
  group1 = rep(
    "Macrophage_like",
    3
  ),
  group2 = c(
    "Microglia_like",
    "Monocyte_like",
    "DC_like"
  ),
  y = y_max +
    c(
      0.07,
      0.15,
      0.23
    ) * y_span,
  significance = pairwise_mac$significance
)


# ============================================================
# 41. FIGURE 15
#
# White circles = sample-level means
# Black diamonds = cell-level overall means
#
# Stars use BH-adjusted P values.
# ============================================================

p15 <- ggplot(
  sen_df,
  aes(
    x = lineage,
    y = SenMayo_AUCell,
    fill = lineage
  )
) +
  
  geom_violin(
    trim = FALSE,
    scale = "width",
    alpha = 0.88,
    linewidth = 0.45
  ) +
  
  geom_boxplot(
    width = 0.11,
    outlier.shape = NA,
    fill = "white",
    linewidth = 0.55
  ) +
  
  geom_point(
    data = sample_sen,
    aes(
      x = lineage,
      y = mean_SenMayo
    ),
    inherit.aes = FALSE,
    position = position_jitter(
      width = 0.07,
      height = 0
    ),
    shape = 21,
    size = 2.5,
    stroke = 0.7,
    fill = "white",
    color = "black"
  ) +
  
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 23,
    size = 3.2,
    fill = "black",
    color = "black"
  ) +
  
  scale_fill_manual(
    values = lineage_cols[
      four_lineages
    ]
  ) +
  
  scale_x_discrete(
    labels = lineage_labels
  ) +
  
  # Macrophage vs Microglia
  geom_segment(
    data = annotation_df,
    aes(
      x = group1,
      xend = group2,
      y = y,
      yend = y
    ),
    inherit.aes = FALSE,
    linewidth = 0.55,
    color = "black"
  ) +
  
  # Left vertical bracket ends
  geom_segment(
    data = annotation_df,
    aes(
      x = group1,
      xend = group1,
      y = y,
      yend = y - 0.015 * y_span
    ),
    inherit.aes = FALSE,
    linewidth = 0.55,
    color = "black"
  ) +
  
  # Right vertical bracket ends
  geom_segment(
    data = annotation_df,
    aes(
      x = group2,
      xend = group2,
      y = y,
      yend = y - 0.015 * y_span
    ),
    inherit.aes = FALSE,
    linewidth = 0.55,
    color = "black"
  ) +
  
  # Put star above the compared group
  geom_text(
    data = annotation_df,
    aes(
      x = group2,
      y = y + 0.012 * y_span,
      label = significance
    ),
    inherit.aes = FALSE,
    size = 5,
    fontface = "bold",
    color = "black"
  ) +
  
  coord_cartesian(
    ylim = c(
      y_min,
      y_max + 0.30 * y_span
    ),
    clip = "off"
  ) +
  
  labs(
    title = "SenMayo activity across T21-defined myeloid lineages",
    subtitle = paste0(
      "Macrophage/TAM compared with each other lineage; ",
      "Wilcoxon rank-sum tests with BH correction"
    ),
    x = NULL,
    y = "SenMayo AUCell score"
  ) +
  
  theme_classic(
    base_size = 13
  ) +
  
  theme(
    legend.position = "none",
    
    plot.title = element_text(
      face = "bold",
      size = 17,
      hjust = 0.5
    ),
    
    plot.subtitle = element_text(
      size = 9.5,
      hjust = 0.5
    ),
    
    axis.text.x = element_text(
      size = 9.5,
      color = "black"
    ),
    
    axis.text.y = element_text(
      color = "black"
    ),
    
    plot.margin = margin(
      10,
      15,
      5,
      5
    )
  )


print(p15)


ggsave(
  filename = file.path(
    base_dir,
    "15_Myeloid_T21_SenMayo_comparison.pdf"
  ),
  plot = p15,
  device = "pdf",
  width = 7.8,
  height = 6.3
)


# ============================================================
# 42. FINAL REPORT
# ============================================================

cat("\n\n")
cat("############################################################\n")
cat("# FINAL T21 REPORT\n")
cat("############################################################\n")


cat("\n--- FINAL LINEAGE COUNTS ---\n")

final_report <- data.frame(
  Lineage = names(final_counts),
  n = as.numeric(final_counts),
  Percent = round(
    as.numeric(final_pct),
    2
  )
)

print(
  final_report,
  row.names = FALSE
)


cat("\n--- SenMayo SUMMARY ---\n")

print(
  sen_summary,
  row.names = FALSE
)


cat("\n--- MACROPHAGE vs EACH OTHER LINEAGE ---\n")

print(
  pairwise_mac,
  row.names = FALSE
)


cat("\n--- FINAL OUTPUT FILES ---\n")

cat(
  file.path(
    base_dir,
    "13_Myeloid_T21_UCell_lineage_gating.pdf"
  ),
  "\n"
)

cat(
  file.path(
    base_dir,
    "14_Myeloid_T21_marker_validation.pdf"
  ),
  "\n"
)

cat(
  file.path(
    base_dir,
    "15_Myeloid_T21_SenMayo_comparison.pdf"
  ),
  "\n"
)

cat(
  final_rds,
  "\n"
)


cat("\n############################################################\n")
cat("# DONE\n")









# ============================================================
# Re-draw Figure 15
# Keep the original style and statistics
# ONLY remove the white sample-level points
#
# Output:
# D:/衰老2V2重做/15_Myeloid_T21_SenMayo_comparison.pdf
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
})

base_dir <- "D:/衰老2V2重做"

rds_file <- file.path(
  base_dir,
  "RDS",
  "GBM2v2_myeloid_FINAL_T21_annotation.rds"
)

myeloid_clean <- readRDS(rds_file)
DefaultAssay(myeloid_clean) <- "RNA"


# ============================================================
# 1. Prepare data
# ============================================================

four_lineages <- c(
  "Macrophage_like",
  "Microglia_like",
  "Monocyte_like",
  "DC_like"
)

sen_df <- myeloid_clean@meta.data %>%
  as.data.frame() %>%
  dplyr::filter(
    myeloid_lineage_T21 %in% four_lineages
  ) %>%
  dplyr::mutate(
    lineage = factor(
      myeloid_lineage_T21,
      levels = four_lineages
    )
  )


# ============================================================
# 2. Summary statistics
# ============================================================

sen_summary <- sen_df %>%
  dplyr::group_by(lineage) %>%
  dplyr::summarise(
    n = dplyr::n(),
    mean = mean(SenMayo_AUCell, na.rm = TRUE),
    median = median(SenMayo_AUCell, na.rm = TRUE),
    q25 = as.numeric(quantile(SenMayo_AUCell, 0.25, na.rm = TRUE)),
    q75 = as.numeric(quantile(SenMayo_AUCell, 0.75, na.rm = TRUE)),
    .groups = "drop"
  )

cat("\n============================================\n")
cat("FINAL T21 SenMayo SUMMARY\n")
cat("============================================\n")
print(sen_summary)


# ============================================================
# 3. Overall Kruskal-Wallis
# ============================================================

kw <- kruskal.test(
  SenMayo_AUCell ~ lineage,
  data = sen_df
)

cat("\n============================================\n")
cat("GLOBAL KRUSKAL-WALLIS\n")
cat("============================================\n")
print(kw)


# ============================================================
# 4. Macrophage vs each other lineage
#    Wilcoxon rank-sum + BH correction
# ============================================================

comparison_groups <- c(
  "Microglia_like",
  "Monocyte_like",
  "DC_like"
)

mac_vector <- sen_df$SenMayo_AUCell[
  sen_df$lineage == "Macrophage_like"
]

pairwise_mac <- lapply(
  comparison_groups,
  function(g) {
    
    other_vector <- sen_df$SenMayo_AUCell[
      sen_df$lineage == g
    ]
    
    wt <- wilcox.test(
      mac_vector,
      other_vector,
      exact = FALSE
    )
    
    data.frame(
      group1 = "Macrophage_like",
      group2 = g,
      n_Macrophage = length(mac_vector),
      n_other = length(other_vector),
      mean_Macrophage = mean(mac_vector, na.rm = TRUE),
      mean_other = mean(other_vector, na.rm = TRUE),
      delta_Mac_minus_other =
        mean(mac_vector, na.rm = TRUE) -
        mean(other_vector, na.rm = TRUE),
      p_value = wt$p.value
    )
  }
) %>%
  dplyr::bind_rows()

pairwise_mac$p_adj_BH <- p.adjust(
  pairwise_mac$p_value,
  method = "BH"
)

pairwise_mac$significance <- dplyr::case_when(
  pairwise_mac$p_adj_BH < 0.0001 ~ "****",
  pairwise_mac$p_adj_BH < 0.001  ~ "***",
  pairwise_mac$p_adj_BH < 0.01   ~ "**",
  pairwise_mac$p_adj_BH < 0.05   ~ "*",
  TRUE                           ~ "ns"
)

cat("\n============================================\n")
cat("MACROPHAGE vs OTHER LINEAGES\n")
cat("Wilcoxon + BH correction\n")
cat("============================================\n")
print(pairwise_mac, row.names = FALSE)


# ============================================================
# 5. Labels and colors
# ============================================================

lineage_n <- table(sen_df$lineage)

lineage_labels <- c(
  "Macrophage_like" = paste0("Macrophage\n(n=", lineage_n["Macrophage_like"], ")"),
  "Microglia_like"  = paste0("Microglia\n(n=", lineage_n["Microglia_like"], ")"),
  "Monocyte_like"   = paste0("Monocyte\n(n=", lineage_n["Monocyte_like"], ")"),
  "DC_like"         = paste0("DC\n(n=", lineage_n["DC_like"], ")")
)

lineage_cols <- c(
  "Macrophage_like" = "#D95F5F",
  "Microglia_like"  = "#4DBBD5",
  "Monocyte_like"   = "#E6AB02",
  "DC_like"         = "#66A61E"
)


# ============================================================
# 6. Annotation positions
#    Keep the original style
# ============================================================

y_max <- max(
  sen_df$SenMayo_AUCell,
  na.rm = TRUE
)

y_range <- diff(
  range(
    sen_df$SenMayo_AUCell,
    na.rm = TRUE
  )
)

if (y_range == 0) {
  y_range <- 0.01
}

annotation_df <- pairwise_mac %>%
  dplyr::mutate(
    x1 = 1,
    x2 = c(2, 3, 4),
    y  = y_max + c(0.07, 0.15, 0.23) * y_range
  )


# ============================================================
# 7. Draw figure 15
#    Difference from previous version:
#    REMOVE the white sample-level circles
# ============================================================

p15 <- ggplot(
  sen_df,
  aes(
    x = lineage,
    y = SenMayo_AUCell,
    fill = lineage
  )
) +
  
  geom_violin(
    trim = FALSE,
    scale = "width",
    alpha = 0.88,
    linewidth = 0.45
  ) +
  
  geom_boxplot(
    width = 0.11,
    outlier.shape = NA,
    fill = "white",
    linewidth = 0.55
  ) +
  
  # overall cell mean only (black diamond)
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 23,
    size = 3,
    fill = "black",
    color = "black"
  ) +
  
  scale_fill_manual(
    values = lineage_cols
  ) +
  
  scale_x_discrete(
    labels = lineage_labels
  ) +
  
  # statistical brackets
  geom_segment(
    data = annotation_df,
    aes(
      x = x1,
      xend = x2,
      y = y,
      yend = y
    ),
    inherit.aes = FALSE,
    linewidth = 0.55,
    color = "black"
  ) +
  
  geom_segment(
    data = annotation_df,
    aes(
      x = x1,
      xend = x1,
      y = y,
      yend = y - 0.015 * y_range
    ),
    inherit.aes = FALSE,
    linewidth = 0.55
  ) +
  
  geom_segment(
    data = annotation_df,
    aes(
      x = x2,
      xend = x2,
      y = y,
      yend = y - 0.015 * y_range
    ),
    inherit.aes = FALSE,
    linewidth = 0.55
  ) +
  
  geom_text(
    data = annotation_df,
    aes(
      x = (x1 + x2) / 2,
      y = y + 0.015 * y_range,
      label = significance
    ),
    inherit.aes = FALSE,
    size = 5,
    fontface = "bold"
  ) +
  
  coord_cartesian(
    ylim = c(
      min(sen_df$SenMayo_AUCell, na.rm = TRUE),
      y_max + 0.30 * y_range
    ),
    clip = "off"
  ) +
  
  labs(
    title = "SenMayo activity across T21-defined myeloid lineages",
    subtitle = "Macrophage/TAM compared with each other lineage; Wilcoxon rank-sum tests with BH correction",
    x = NULL,
    y = "SenMayo AUCell score"
  ) +
  
  theme_classic(
    base_size = 13
  ) +
  
  theme(
    legend.position = "none",
    plot.title = element_text(
      face = "bold",
      size = 17,
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      size = 9.5,
      hjust = 0.5
    ),
    axis.text.x = element_text(
      size = 9.5,
      color = "black"
    ),
    axis.text.y = element_text(
      color = "black"
    ),
    plot.margin = margin(10, 15, 5, 5)
  )

print(p15)


# ============================================================
# 8. Save PDF
# ============================================================

out_pdf <- file.path(
  base_dir,
  "15_Myeloid_T21_SenMayo_comparison.pdf"
)

ggsave(
  filename = out_pdf,
  plot = p15,
  device = "pdf",
  width = 7.8,
  height = 6.3
)

cat("\n============================================\n")
cat("PDF saved:\n")
cat(out_pdf, "\n")
cat("============================================\n")








# ============================================================
# Figure 17
# Primary vs Recurrent SenMayo comparison across ALL FOUR
# T21-defined myeloid lineages, explicitly including DC
#
# Output:
# D:/衰老2V2重做/17_Myeloid_T21_Primary_vs_Recurrent_SenMayo_with_DC.pdf
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
})

base_dir <- "D:/衰老2V2重做"

rds_file <- file.path(
  base_dir,
  "RDS",
  "GBM2v2_myeloid_FINAL_T21_annotation.rds"
)

myeloid_clean <- readRDS(rds_file)
DefaultAssay(myeloid_clean) <- "RNA"


# ============================================================
# 1. Basic checks
# ============================================================

required_cols <- c(
  "myeloid_lineage_T21",
  "SenMayo_AUCell",
  "progression",
  "sample_id",
  "pair"
)

missing_cols <- setdiff(
  required_cols,
  colnames(myeloid_clean@meta.data)
)

if (length(missing_cols) > 0) {
  stop(
    "Missing metadata columns: ",
    paste(missing_cols, collapse = ", ")
  )
}


# ============================================================
# 2. Prepare dataframe
#    This time, FORCE all four lineages to be retained.
# ============================================================

target_lineages <- c(
  "Macrophage_like",
  "Monocyte_like",
  "Microglia_like",
  "DC_like"
)

plot_df <- myeloid_clean@meta.data %>%
  as.data.frame() %>%
  dplyr::filter(
    myeloid_lineage_T21 %in% target_lineages
  ) %>%
  dplyr::mutate(
    lineage = factor(
      myeloid_lineage_T21,
      levels = target_lineages
    ),
    progression = factor(
      progression,
      levels = c("Primary", "Recurrent")
    )
  )


# ============================================================
# 3. Cell counts by lineage and progression
# ============================================================

cell_count_table <- plot_df %>%
  dplyr::count(
    lineage,
    progression,
    name = "n_cells"
  ) %>%
  tidyr::pivot_wider(
    names_from = progression,
    values_from = n_cells,
    values_fill = 0
  )

cat("\n============================================\n")
cat("CELL COUNTS BY LINEAGE AND PROGRESSION\n")
cat("============================================\n")
print(cell_count_table)


# ============================================================
# 4. Relative SenMayo score
#
# Z-score within each lineage
# ============================================================

plot_df <- plot_df %>%
  dplyr::group_by(lineage) %>%
  dplyr::mutate(
    SenMayo_relative = as.numeric(scale(SenMayo_AUCell))
  ) %>%
  dplyr::ungroup()


# ============================================================
# 5. Statistics within each lineage
#
# Primary vs Recurrent
# - Wilcoxon rank-sum
# - BH correction across 4 lineages
#
# If one lineage lacks one group entirely, return NA.
# ============================================================

stat_list <- lapply(
  levels(plot_df$lineage),
  function(lin) {
    
    sub_df <- plot_df %>%
      dplyr::filter(lineage == lin)
    
    x_primary <- sub_df$SenMayo_relative[
      sub_df$progression == "Primary"
    ]
    
    x_recurrent <- sub_df$SenMayo_relative[
      sub_df$progression == "Recurrent"
    ]
    
    n_primary <- length(x_primary)
    n_recurrent <- length(x_recurrent)
    
    mean_primary <- mean(x_primary, na.rm = TRUE)
    mean_recurrent <- mean(x_recurrent, na.rm = TRUE)
    
    mean_shift_SD <- mean_recurrent - mean_primary
    
    median_primary <- median(x_primary, na.rm = TRUE)
    median_recurrent <- median(x_recurrent, na.rm = TRUE)
    
    p_value <- NA_real_
    
    if (n_primary >= 1 && n_recurrent >= 1) {
      p_value <- tryCatch(
        wilcox.test(
          x_primary,
          x_recurrent,
          exact = FALSE
        )$p.value,
        error = function(e) NA_real_
      )
    }
    
    data.frame(
      lineage = lin,
      n_primary = n_primary,
      n_recurrent = n_recurrent,
      mean_primary = mean_primary,
      mean_recurrent = mean_recurrent,
      mean_shift_SD = mean_shift_SD,
      median_primary = median_primary,
      median_recurrent = median_recurrent,
      p_value = p_value
    )
  }
)

stat_df <- dplyr::bind_rows(stat_list)

stat_df$p_adj_BH <- p.adjust(
  stat_df$p_value,
  method = "BH"
)

stat_df$significance <- dplyr::case_when(
  is.na(stat_df$p_adj_BH)      ~ "NA",
  stat_df$p_adj_BH < 0.0001    ~ "****",
  stat_df$p_adj_BH < 0.001     ~ "***",
  stat_df$p_adj_BH < 0.01      ~ "**",
  stat_df$p_adj_BH < 0.05      ~ "*",
  TRUE                         ~ "ns"
)

stat_df$mean_shift_label <- paste0(
  "Mean shift = ",
  ifelse(stat_df$mean_shift_SD >= 0, "+", ""),
  sprintf("%.2f", stat_df$mean_shift_SD),
  " SD"
)

cat("\n============================================\n")
cat("PRIMARY vs RECURRENT STATISTICS BY LINEAGE\n")
cat("============================================\n")
print(stat_df, row.names = FALSE)


# ============================================================
# 6. Sample-level summary
# ============================================================

sample_level_summary <- plot_df %>%
  dplyr::group_by(
    lineage,
    pair,
    sample_id,
    progression
  ) %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    mean_SenMayo = mean(SenMayo_AUCell, na.rm = TRUE),
    mean_relative = mean(SenMayo_relative, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n============================================\n")
cat("SAMPLE-LEVEL SUMMARY\n")
cat("============================================\n")
print(sample_level_summary)


# ============================================================
# 7. Facet labels
# ============================================================

lineage_label_map <- c(
  "Macrophage_like" = "Macrophage-like",
  "Monocyte_like"   = "Monocyte-like",
  "Microglia_like"  = "Microglia-like",
  "DC_like"         = "DC-like"
)

plot_df$lineage_label <- factor(
  lineage_label_map[as.character(plot_df$lineage)],
  levels = lineage_label_map[target_lineages]
)

stat_df$lineage_label <- factor(
  lineage_label_map[as.character(stat_df$lineage)],
  levels = levels(plot_df$lineage_label)
)


# ============================================================
# 8. Annotation positions per facet
# ============================================================

facet_ymax <- plot_df %>%
  dplyr::group_by(lineage_label) %>%
  dplyr::summarise(
    y_max = max(SenMayo_relative, na.rm = TRUE),
    y_min = min(SenMayo_relative, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    y_span = y_max - y_min,
    y_span = ifelse(y_span == 0, 1, y_span)
  )

stat_df <- stat_df %>%
  dplyr::left_join(
    facet_ymax,
    by = "lineage_label"
  ) %>%
  dplyr::mutate(
    bracket_y = y_max + 0.16 * y_span,
    star_y = y_max + 0.27 * y_span,
    shift_y = y_max + 0.41 * y_span
  )


# ============================================================
# 9. Colors
# ============================================================

group_cols <- c(
  "Primary"   = "#8E8AC8",
  "Recurrent" = "#8FD0D1"
)


# ============================================================
# 10. Draw figure 17
#    2 x 2 layout for all four lineages
# ============================================================

p17 <- ggplot(
  plot_df,
  aes(
    x = progression,
    y = SenMayo_relative,
    fill = progression
  )
) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.45,
    color = "grey55"
  ) +
  
  geom_violin(
    trim = FALSE,
    scale = "width",
    linewidth = 0.5,
    alpha = 0.9
  ) +
  
  geom_boxplot(
    width = 0.12,
    outlier.shape = NA,
    fill = "white",
    color = "black",
    linewidth = 0.55
  ) +
  
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 21,
    size = 2.1,
    stroke = 0.6,
    fill = "black",
    color = "black"
  ) +
  
  facet_wrap(
    ~ lineage_label,
    nrow = 2,
    scales = "free_y"
  ) +
  
  scale_fill_manual(
    values = group_cols
  ) +
  
  scale_x_discrete(
    labels = c(
      "Primary" = "pGB",
      "Recurrent" = "rGB"
    )
  ) +
  
  # bracket
  geom_segment(
    data = stat_df,
    aes(
      x = 1,
      xend = 2,
      y = bracket_y,
      yend = bracket_y
    ),
    inherit.aes = FALSE,
    linewidth = 0.55,
    color = "black"
  ) +
  
  geom_segment(
    data = stat_df,
    aes(
      x = 1,
      xend = 1,
      y = bracket_y,
      yend = bracket_y - 0.06 * y_span
    ),
    inherit.aes = FALSE,
    linewidth = 0.55,
    color = "black"
  ) +
  
  geom_segment(
    data = stat_df,
    aes(
      x = 2,
      xend = 2,
      y = bracket_y,
      yend = bracket_y - 0.06 * y_span
    ),
    inherit.aes = FALSE,
    linewidth = 0.55,
    color = "black"
  ) +
  
  # significance
  geom_text(
    data = stat_df,
    aes(
      x = 1.5,
      y = star_y,
      label = significance
    ),
    inherit.aes = FALSE,
    fontface = "bold",
    size = 5.0
  ) +
  
  # mean shift label
  geom_text(
    data = stat_df,
    aes(
      x = 1.5,
      y = shift_y,
      label = mean_shift_label
    ),
    inherit.aes = FALSE,
    size = 4.0
  ) +
  
  labs(
    title = "Primary vs recurrent SenMayo activity across T21-defined myeloid lineages",
    x = NULL,
    y = "Relative SenMayo score"
  ) +
  
  theme_classic(
    base_size = 13
  ) +
  
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    plot.title = element_text(
      face = "bold",
      size = 16,
      hjust = 0.5
    ),
    axis.text.x = element_text(
      size = 11,
      color = "black"
    ),
    axis.text.y = element_text(
      color = "black"
    ),
    axis.title.y = element_text(
      size = 13
    ),
    plot.margin = margin(12, 18, 8, 8)
  )

print(p17)


# ============================================================
# 11. Save pdf
# ============================================================

out_pdf <- file.path(
  base_dir,
  "17_Myeloid_T21_Primary_vs_Recurrent_SenMayo_with_DC.pdf"
)

ggsave(
  filename = out_pdf,
  plot = p17,
  device = "pdf",
  width = 9.2,
  height = 7.2
)

cat("\n============================================\n")
cat("PDF saved:\n")
cat(out_pdf, "\n")
cat("============================================\n")










# ============================================================
# Load objects required for final Figure 18-19
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(scales)
})

base_dir <- "D:/衰老2V2重做"
rds_dir  <- file.path(base_dir, "RDS")


# ============================================================
# 1. Load all-cell object (pbmc)
#
# Prefer current pbmc in environment.
# If not present, try several candidate RDS files.
# ============================================================

if (!exists("pbmc")) {
  
  candidate_pbmc_rds <- c(
    file.path(rds_dir, "GBM2v2_final_annotated_with_paired_metadata.rds"),
    file.path(rds_dir, "GBM2v2_final_annotated.rds"),
    file.path(rds_dir, "GBM2v2_annotated.rds")
  )
  
  existing_pbmc_rds <- candidate_pbmc_rds[
    file.exists(candidate_pbmc_rds)
  ]
  
  if (length(existing_pbmc_rds) == 0) {
    stop(
      paste0(
        "Cannot find all-cell pbmc RDS.\n",
        "If pbmc is already in your R environment, rerun this code after loading it.\n",
        "Tried:\n",
        paste(candidate_pbmc_rds, collapse = "\n")
      )
    )
  }
  
  pbmc <- readRDS(existing_pbmc_rds[1])
  
  cat("\nLoaded all-cell object:\n")
  cat(existing_pbmc_rds[1], "\n")
} else {
  cat("\nUsing pbmc currently in R environment.\n")
}


# ============================================================
# 2. Load final T21 myeloid object
# ============================================================

if (!exists("myeloid_clean")) {
  
  myeloid_rds <- file.path(
    rds_dir,
    "GBM2v2_myeloid_FINAL_T21_annotation.rds"
  )
  
  if (!file.exists(myeloid_rds)) {
    stop(
      paste0(
        "Cannot find myeloid T21 RDS:\n",
        myeloid_rds
      )
    )
  }
  
  myeloid_clean <- readRDS(myeloid_rds)
  
  cat("\nLoaded myeloid object:\n")
  cat(myeloid_rds, "\n")
} else {
  cat("\nUsing myeloid_clean currently in R environment.\n")
}


# ============================================================
# 3. Detect all-cell type column
# ============================================================

allcell_type_candidates <- c(
  "celltype_annotation",
  "celltype",
  "CellType",
  "annotation",
  "cell_type"
)

allcell_type_col <- allcell_type_candidates[
  allcell_type_candidates %in% colnames(pbmc@meta.data)
][1]

if (is.na(allcell_type_col) || length(allcell_type_col) == 0) {
  stop(
    paste0(
      "Cannot find all-cell type annotation column in pbmc metadata.\n",
      "Please check column names."
    )
  )
}

if (!"SenMayo_AUCell" %in% colnames(pbmc@meta.data)) {
  stop("pbmc@meta.data does not contain SenMayo_AUCell.")
}

cat("\nAll-cell type column used: ", allcell_type_col, "\n", sep = "")


# ============================================================
# 4. Basic checks for myeloid object
# ============================================================

required_myeloid_cols <- c(
  "myeloid_lineage_T21",
  "SenMayo_AUCell"
)

missing_myeloid_cols <- setdiff(
  required_myeloid_cols,
  colnames(myeloid_clean@meta.data)
)

if (length(missing_myeloid_cols) > 0) {
  stop(
    paste(
      "Missing columns in myeloid_clean:",
      paste(missing_myeloid_cols, collapse = ", ")
    )
  )
}


# ============================================================
# Figure 18-19
#
# Figure 18:
# Composition of SenMayo-high cells across MAJOR cell types
#
# Major cell types are exactly:
# Tumor
# Prol.tumor
# Myeloid
# Oligodendrocyte
# Endothelial
# Pericyte
#
# Figure 19:
# Composition of SenMayo-high myeloid cells
#
# Reader-facing names:
# Macrophage
# Microglia
# Monocyte
# Dendritic cell
#
# Output:
# D:/衰老2V2重做/
# ============================================================


suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})


base_dir <- "D:/衰老2V2重做"
rds_dir  <- file.path(base_dir, "RDS")


# ============================================================
# 1. Check all-cell object
# ============================================================

if (!exists("pbmc")) {
  stop(
    paste0(
      "Cannot find the all-cell Seurat object 'pbmc'.\n",
      "Please load your final all-cell object first."
    )
  )
}


# ============================================================
# 2. Load final myeloid object
# ============================================================

if (!exists("myeloid_clean")) {
  
  myeloid_rds <- file.path(
    rds_dir,
    "GBM2v2_myeloid_FINAL_T21_annotation.rds"
  )
  
  if (!file.exists(myeloid_rds)) {
    stop(
      paste0(
        "Cannot find myeloid RDS:\n",
        myeloid_rds
      )
    )
  }
  
  myeloid_clean <- readRDS(
    myeloid_rds
  )
}


# ============================================================
# 3. Identify the all-cell annotation column
# ============================================================

candidate_cols <- c(
  "celltype_annotation",
  "celltype",
  "CellType",
  "annotation",
  "cell_type"
)

allcell_type_col <- candidate_cols[
  candidate_cols %in% colnames(pbmc@meta.data)
][1]


if (is.na(allcell_type_col)) {
  
  stop(
    paste0(
      "Cannot automatically identify the all-cell annotation column.\n",
      "Available metadata columns are:\n",
      paste(
        colnames(pbmc@meta.data),
        collapse = ", "
      )
    )
  )
}


cat(
  "\nAll-cell annotation column used: ",
  allcell_type_col,
  "\n",
  sep = ""
)


# ============================================================
# 4. Check SenMayo score
# ============================================================

if (!"SenMayo_AUCell" %in% colnames(pbmc@meta.data)) {
  stop("SenMayo_AUCell is missing from pbmc metadata.")
}

if (!"SenMayo_AUCell" %in% colnames(myeloid_clean@meta.data)) {
  stop("SenMayo_AUCell is missing from myeloid_clean metadata.")
}

if (!"myeloid_lineage_T21" %in% colnames(myeloid_clean@meta.data)) {
  stop("Final myeloid lineage column is missing.")
}


# ============================================================
# 5. Function: exact top 20%
#
# Exactly ceiling(N * 0.20) cells are selected.
# ============================================================

flag_top20 <- function(x) {
  
  n_top <- ceiling(
    length(x) * 0.20
  )
  
  ranks <- rank(
    -x,
    ties.method = "first"
  )
  
  ranks <= n_top
}


# ============================================================
# 6. Convert detailed annotation to the SAME major cell types
#    used in the original tSNE figure
#
# IMPORTANT:
# Tumor_0 / Tumor_1 / Tumor_3 / Tumor_5 -> Tumor
#
# Prol.tumor stays as Prol.tumor
# ============================================================

collapse_to_major <- function(x) {
  
  x <- as.character(x)
  
  dplyr::case_when(
    
    # --------------------------------------------------------
    # Tumor clusters -> Tumor
    # --------------------------------------------------------
    
    grepl(
      "^Tumor(_[0-9]+)?$",
      x
    ) ~ "Tumor",
    
    
    # --------------------------------------------------------
    # Proliferating tumor stays separate
    # --------------------------------------------------------
    
    x == "Prol.tumor" ~ "Prol.tumor",
    
    
    # --------------------------------------------------------
    # Other original major classes
    # --------------------------------------------------------
    
    x == "Myeloid" ~ "Myeloid",
    
    x == "Oligodendrocyte" ~ "Oligodendrocyte",
    
    x == "Endothelial" ~ "Endothelial",
    
    x == "Pericyte" ~ "Pericyte",
    
    
    # --------------------------------------------------------
    # Preserve unexpected labels so we can detect them
    # --------------------------------------------------------
    
    TRUE ~ x
  )
}


# ============================================================
# 7. Prepare all-cell dataframe
# ============================================================

all_df <- pbmc@meta.data %>%
  as.data.frame() %>%
  mutate(
    
    original_celltype =
      .data[[allcell_type_col]],
    
    major_celltype =
      collapse_to_major(
        original_celltype
      )
  )


# ============================================================
# 8. Check resulting major types
# ============================================================

cat("\n============================================\n")
cat("MAJOR CELL TYPES AFTER MERGING\n")
cat("============================================\n")

print(
  table(
    all_df$major_celltype
  )
)


# ============================================================
# 9. Fixed major-cell order
# ============================================================

major_levels <- c(
  "Tumor",
  "Prol.tumor",
  "Myeloid",
  "Oligodendrocyte",
  "Endothelial",
  "Pericyte"
)


# Warn if unexpected labels remain
unexpected_types <- setdiff(
  unique(all_df$major_celltype),
  major_levels
)


if (length(unexpected_types) > 0) {
  
  warning(
    paste0(
      "Unexpected cell types remain after merging: ",
      paste(
        unexpected_types,
        collapse = ", "
      )
    )
  )
}


# ============================================================
# 10. Define top 20% SenMayo among ALL cells
# ============================================================

all_df$SenMayo_high <- flag_top20(
  all_df$SenMayo_AUCell
)


all_high <- all_df %>%
  filter(
    SenMayo_high
  )


cat("\n============================================\n")
cat("ALL-CELL SenMayo-HIGH CELLS\n")
cat("============================================\n")

cat(
  "Total cells = ",
  nrow(all_df),
  "\n",
  sep = ""
)

cat(
  "Top 20% cells = ",
  nrow(all_high),
  "\n",
  sep = ""
)


# ============================================================
# ============================================================
# 11. Figure 18 composition table
# FIXED VERSION - do not use count()
# ============================================================

all_high$major_celltype <- as.character(
  all_high$major_celltype
)

pie18_df <- all_high %>%
  dplyr::group_by(major_celltype) %>%
  dplyr::summarise(
    n = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    major_celltype = factor(
      major_celltype,
      levels = major_levels
    )
  ) %>%
  dplyr::arrange(major_celltype) %>%
  dplyr::mutate(
    pct = n / sum(n) * 100,
    label = paste0(
      as.character(major_celltype),
      "\n",
      "n=", n,
      "\n",
      sprintf("%.1f%%", pct)
    )
  )


cat("\n============================================\n")
cat("FIGURE 18 COMPOSITION\n")
cat("============================================\n")

print(
  pie18_df,
  row.names = FALSE
)


# ============================================================
# 12. Major-cell colors
# ============================================================

major_colors <- c(
  "Tumor" = "#D39A00",
  "Prol.tumor" = "#E76AB3",
  "Myeloid" = "#F07167",
  "Oligodendrocyte" = "#8E8AC8",
  "Endothelial" = "#7CAE00",
  "Pericyte" = "#1C9BE5"
)


# ============================================================
# 13. Figure 18
# ============================================================

p18 <- ggplot(
  pie18_df,
  aes(
    x = "",
    y = n,
    fill = major_celltype
  )
) +
  
  geom_col(
    width = 1,
    color = "white",
    linewidth = 0.6
  ) +
  
  coord_polar(
    theta = "y"
  ) +
  
  geom_text(
    aes(
      label = label
    ),
    position = position_stack(
      vjust = 0.5
    ),
    size = 4.0,
    lineheight = 0.95
  ) +
  
  scale_fill_manual(
    values = major_colors,
    drop = FALSE
  ) +
  
  labs(
    title = "Major cell-type composition of SenMayo-high cells",
    subtitle = paste0(
      "SenMayo-high cells were defined as the top 20% across all cells (n = ",
      nrow(all_high),
      ")"
    ),
    fill = "Cell type"
  ) +
  
  theme_void(
    base_size = 12
  ) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      size = 16,
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      size = 10.5,
      hjust = 0.5
    ),
    legend.title = element_text(
      size = 11
    ),
    legend.text = element_text(
      size = 10
    ),
    legend.position = "right"
  )


print(p18)


pdf18 <- file.path(
  base_dir,
  "18_SenMayo_high_major_celltype_composition.pdf"
)


ggsave(
  filename = pdf18,
  plot = p18,
  device = "pdf",
  width = 8.5,
  height = 6.8
)


# ============================================================
# 14. Prepare four myeloid populations
# ============================================================

myeloid_internal <- c(
  "Macrophage_like",
  "Microglia_like",
  "Monocyte_like",
  "DC_like"
)


clean_lineage_names <- c(
  "Macrophage_like" = "Macrophage",
  "Microglia_like" = "Microglia",
  "Monocyte_like" = "Monocyte",
  "DC_like" = "Dendritic cell"
)


my_df <- myeloid_clean@meta.data %>%
  as.data.frame() %>%
  dplyr::filter(
    myeloid_lineage_T21 %in% myeloid_internal
  )


# reader-facing names
my_df$lineage <- clean_lineage_names[
  as.character(my_df$myeloid_lineage_T21)
]


# ============================================================
# 15. Define top 20% SenMayo among four myeloid lineages
# ============================================================

my_df$SenMayo_high <- flag_top20(
  my_df$SenMayo_AUCell
)


my_high <- my_df %>%
  dplyr::filter(
    SenMayo_high
  )


cat("\n============================================\n")
cat("MYELOID SenMayo-HIGH CELLS\n")
cat("============================================\n")

cat(
  "Four-lineage myeloid cells = ",
  nrow(my_df),
  "\n",
  sep = ""
)

cat(
  "Top 20% myeloid cells = ",
  nrow(my_high),
  "\n",
  sep = ""
)


# ============================================================
# 16. Figure 19 composition table
# FIXED VERSION - do not use count()
# ============================================================

lineage_levels <- c(
  "Macrophage",
  "Microglia",
  "Monocyte",
  "Dendritic cell"
)


my_high$lineage <- as.character(
  my_high$lineage
)


pie19_df <- my_high %>%
  dplyr::group_by(lineage) %>%
  dplyr::summarise(
    n = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    lineage = factor(
      lineage,
      levels = lineage_levels
    )
  ) %>%
  dplyr::arrange(lineage) %>%
  dplyr::mutate(
    pct = n / sum(n) * 100,
    label = paste0(
      as.character(lineage),
      "\n",
      "n=", n,
      "\n",
      sprintf("%.1f%%", pct)
    )
  )


cat("\n============================================\n")
cat("FIGURE 19 COMPOSITION\n")
cat("============================================\n")

print(
  pie19_df,
  row.names = FALSE
)


# ============================================================
# 17. Myeloid colors
# ============================================================

myeloid_colors <- c(
  "Macrophage" = "#D95F5F",
  "Microglia" = "#4DBBD5",
  "Monocyte" = "#E6AB02",
  "Dendritic cell" = "#66A61E"
)


# ============================================================
# 18. Figure 19
# ============================================================

p19 <- ggplot(
  pie19_df,
  aes(
    x = "",
    y = n,
    fill = lineage
  )
) +
  
  geom_col(
    width = 1,
    color = "white",
    linewidth = 0.6
  ) +
  
  coord_polar(
    theta = "y"
  ) +
  
  geom_text(
    aes(
      label = label
    ),
    position = position_stack(
      vjust = 0.5
    ),
    size = 4.2,
    lineheight = 0.95
  ) +
  
  scale_fill_manual(
    values = myeloid_colors,
    drop = FALSE
  ) +
  
  labs(
    title = "Myeloid lineage composition of SenMayo-high cells",
    subtitle = paste0(
      "SenMayo-high cells were defined as the top 20% among myeloid cells (n = ",
      nrow(my_high),
      ")"
    ),
    fill = "Myeloid lineage"
  ) +
  
  theme_void(
    base_size = 12
  ) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      size = 16,
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      size = 10.5,
      hjust = 0.5
    ),
    legend.title = element_text(
      size = 11
    ),
    legend.text = element_text(
      size = 10
    ),
    legend.position = "right"
  )


print(p19)


pdf19 <- file.path(
  base_dir,
  "19_SenMayo_high_myeloid_lineage_composition.pdf"
)


ggsave(
  filename = pdf19,
  plot = p19,
  device = "pdf",
  width = 8.5,
  height = 6.8
)


# ============================================================
# 19. Save tables
# ============================================================

write.csv(
  pie18_df,
  file.path(
    base_dir,
    "18_SenMayo_high_major_celltype_composition.csv"
  ),
  row.names = FALSE
)


write.csv(
  pie19_df,
  file.path(
    base_dir,
    "19_SenMayo_high_myeloid_lineage_composition.csv"
  ),
  row.names = FALSE
)


cat("\n============================================\n")
cat("DONE\n")
cat("============================================\n")

cat(
  pdf18,
  "\n"
)

cat(
  pdf19,
  "\n"
)





