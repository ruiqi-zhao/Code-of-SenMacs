# ============================================================
# DNA damage response heatmap
# Remove reverse / inconsistent pathways
# Ordered by SenMayo AUCell score
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(msigdbr)
  library(AUCell)
  library(SummarizedExperiment)
})

# ============================================================
# 1. 准备 macrophage/TAM-like 对象
# ============================================================

myeloid <- myeloid15
DefaultAssay(myeloid) <- "RNA"

if (!exists("mac")) {
  mac <- subset(
    myeloid,
    subset = myeloid_major_anno_new == "Macrophage/TAM-like"
  )
}

DefaultAssay(mac) <- "RNA"

# 定义 Senescent TAM / Non-senescent TAM
mac_cutoff <- quantile(mac$SenMayo_AUCell, 0.80, na.rm = TRUE)

mac$MacSen_state_intrinsic <- ifelse(
  mac$SenMayo_AUCell >= mac_cutoff,
  "Senescent TAM",
  "Non-senescent TAM"
)

mac$MacSen_state_intrinsic <- factor(
  mac$MacSen_state_intrinsic,
  levels = c("Non-senescent TAM", "Senescent TAM")
)

cat("\n===== Macrophage/TAM-like SenMayo cutoff =====\n")
cat("cutoff =", mac_cutoff, "\n")

cat("\n===== Macrophage/TAM-like groups =====\n")
print(table(mac$MacSen_state_intrinsic))


# ============================================================
# 2. 选择最终保留的 DNA damage response 通路
# 1) Mitotic intra-S DNA damage checkpoint
# 2) Regulation of DNA damage checkpoint
# 3) ATR activation by replication stress
# ============================================================

msig_all <- msigdbr(species = "Homo sapiens")

gene_col <- intersect(
  c("gene_symbol", "human_gene_symbol"),
  colnames(msig_all)
)[1]

if (is.na(gene_col)) {
  stop("msigdbr 结果中没有 gene_symbol 或 human_gene_symbol 列。")
}

pathways_use_final <- c(
  "HALLMARK_P53_PATHWAY",
  "GOBP_CELLULAR_RESPONSE_TO_DNA_DAMAGE_STIMULUS",
  "GOBP_SIGNAL_TRANSDUCTION_IN_RESPONSE_TO_DNA_DAMAGE",
  "GOBP_DNA_DAMAGE_RESPONSE_SIGNAL_TRANSDUCTION_BY_P53_CLASS_MEDIATOR",
  "GOBP_DNA_DAMAGE_INDUCED_PROTEIN_PHOSPHORYLATION",
  "GOBP_POSITIVE_REGULATION_OF_RESPONSE_TO_DNA_DAMAGE_STIMULUS",
  "GOBP_MITOTIC_G2_DNA_DAMAGE_CHECKPOINT_SIGNALING",
  "REACTOME_G1_S_DNA_DAMAGE_CHECKPOINTS",
  "REACTOME_G2_M_DNA_DAMAGE_CHECKPOINT",
  "REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE"
)

term2gene_all <- msig_all %>%
  filter(gs_name %in% pathways_use_final) %>%
  transmute(
    gs_name = gs_name,
    gene = .data[[gene_col]]
  ) %>%
  distinct()

cat("\n===== Pathways found in msigdbr =====\n")
print(unique(term2gene_all$gs_name))

cat("\n===== Pathways missing from msigdbr =====\n")
print(setdiff(pathways_use_final, unique(term2gene_all$gs_name)))

term2gene_list <- split(term2gene_all$gene, term2gene_all$gs_name)

term2gene_list <- lapply(term2gene_list, function(x) {
  intersect(unique(x), rownames(mac))
})

term2gene_list <- term2gene_list[sapply(term2gene_list, length) >= 5]

cat("\n===== Gene number in each selected pathway =====\n")
print(
  data.frame(
    pathway = names(term2gene_list),
    n_genes = sapply(term2gene_list, length)
  ),
  row.names = FALSE
)

if (length(term2gene_list) == 0) {
  stop("没有通路匹配到足够基因，请检查通路名称或基因名。")
}





# ============================================================
# 3. 计算 AUCell score
# ============================================================

expr_mat <- tryCatch(
  GetAssayData(mac, assay = "RNA", layer = "data"),
  error = function(e) GetAssayData(mac, assay = "RNA", slot = "data")
)

set.seed(123)

cells_rankings <- AUCell_buildRankings(
  exprMat = expr_mat,
  plotStats = FALSE,
  verbose = TRUE
)

auc_res_dna_final <- AUCell_calcAUC(
  geneSets = term2gene_list,
  rankings = cells_rankings,
  aucMaxRank = ceiling(0.05 * nrow(expr_mat))
)

auc_mat_dna_final <- SummarizedExperiment::assay(auc_res_dna_final)

cat("\n===== AUCell matrix =====\n")
print(dim(auc_mat_dna_final))

# 写入 meta.data
for (pw in rownames(auc_mat_dna_final)) {
  mac[[paste0(pw, "_AUCell")]] <- as.numeric(auc_mat_dna_final[pw, colnames(mac)])
}



# ============================================================
# 4. 统计学数据
# Senescent TAM vs Non-senescent TAM
# Spearman with SenMayo
# ============================================================

score_cols <- paste0(rownames(auc_mat_dna_final), "_AUCell")

dna_damage_stat_final <- do.call(rbind, lapply(score_cols, function(s) {
  
  x <- mac@meta.data[[s]]
  y <- mac$SenMayo_AUCell
  
  cor_res <- suppressWarnings(
    cor.test(x, y, method = "spearman", exact = FALSE)
  )
  
  x_non <- x[mac$MacSen_state_intrinsic == "Non-senescent TAM"]
  x_sen <- x[mac$MacSen_state_intrinsic == "Senescent TAM"]
  
  wt <- suppressWarnings(
    wilcox.test(x_sen, x_non, exact = FALSE)
  )
  
  data.frame(
    pathway = gsub("_AUCell$", "", s),
    mean_non_senescent = mean(x_non, na.rm = TRUE),
    mean_senescent = mean(x_sen, na.rm = TRUE),
    delta_mean_senescent_minus_non = mean(x_sen, na.rm = TRUE) - mean(x_non, na.rm = TRUE),
    median_non_senescent = median(x_non, na.rm = TRUE),
    median_senescent = median(x_sen, na.rm = TRUE),
    delta_median_senescent_minus_non = median(x_sen, na.rm = TRUE) - median(x_non, na.rm = TRUE),
    spearman_rho_with_SenMayo = unname(cor_res$estimate),
    spearman_p = cor_res$p.value,
    wilcox_p = wt$p.value
  )
}))

dna_damage_stat_final <- as_tibble(dna_damage_stat_final) %>%
  mutate(
    spearman_p_adj_BH = p.adjust(spearman_p, method = "BH"),
    wilcox_p_adj_BH = p.adjust(wilcox_p, method = "BH"),
    direction = case_when(
      delta_mean_senescent_minus_non > 0 ~ "Higher in Senescent TAM",
      delta_mean_senescent_minus_non < 0 ~ "Higher in Non-senescent TAM",
      TRUE ~ "No change"
    ),
    sig_wilcox = case_when(
      wilcox_p_adj_BH < 0.001 ~ "***",
      wilcox_p_adj_BH < 0.01 ~ "**",
      wilcox_p_adj_BH < 0.05 ~ "*",
      TRUE ~ "ns"
    ),
    sig_spearman = case_when(
      spearman_p_adj_BH < 0.001 ~ "***",
      spearman_p_adj_BH < 0.01 ~ "**",
      spearman_p_adj_BH < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  ) %>%
  arrange(desc(spearman_rho_with_SenMayo))

cat("\n===== DNA damage response pathway statistics =====\n")
print(as_tibble(dna_damage_stat_final), n = Inf)

# 简洁版
dna_damage_stat_final_simple <- dna_damage_stat_final %>%
  transmute(
    pathway,
    mean_non_senescent = round(mean_non_senescent, 5),
    mean_senescent = round(mean_senescent, 5),
    delta_mean = round(delta_mean_senescent_minus_non, 5),
    rho_with_SenMayo = round(spearman_rho_with_SenMayo, 3),
    spearman_FDR = signif(spearman_p_adj_BH, 3),
    wilcox_FDR = signif(wilcox_p_adj_BH, 3),
    direction,
    sig_wilcox
  )

cat("\n===== Simplified DNA damage response statistics =====\n")
print(as_tibble(dna_damage_stat_final_simple), n = Inf)

write.csv(
  dna_damage_stat_final,
  "/home/sjq/GSE174554 30v30/results/tables/DNA_damage_response_pathway_statistics_final.csv",
  row.names = FALSE
)












# ============================================================
# Final heatmap
# The earlier incomplete plotting block was removed because it referenced
# heatmap objects before they were created. The complete version starts below.
# ============================================================

# ============================================================
# DNA damage response heatmap
# 保留全部通路，不按显著性筛除
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(grid)
})

# ============================================================
# 1. 保留全部通路
# ============================================================

pathways_keep_all <- c(
  "HALLMARK_P53_PATHWAY",
  "GOBP_CELLULAR_RESPONSE_TO_DNA_DAMAGE_STIMULUS",
  "GOBP_SIGNAL_TRANSDUCTION_IN_RESPONSE_TO_DNA_DAMAGE",
  "GOBP_DNA_DAMAGE_RESPONSE_SIGNAL_TRANSDUCTION_BY_P53_CLASS_MEDIATOR",
  "GOBP_DNA_DAMAGE_INDUCED_PROTEIN_PHOSPHORYLATION",
  "GOBP_POSITIVE_REGULATION_OF_RESPONSE_TO_DNA_DAMAGE_STIMULUS",
  "GOBP_MITOTIC_G2_DNA_DAMAGE_CHECKPOINT_SIGNALING",
  "REACTOME_G1_S_DNA_DAMAGE_CHECKPOINTS",
  "REACTOME_G2_M_DNA_DAMAGE_CHECKPOINT",
  "REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE"
)

auc_mat_plot <- auc_mat_dna_final[
  intersect(pathways_keep_all, rownames(auc_mat_dna_final)),
  ,
  drop = FALSE
]

cat("\n===== Pathways kept in heatmap =====\n")
print(rownames(auc_mat_plot))

# ============================================================
# 2. 按 SenMayo 排序并分成 100 bins
# ============================================================

n_bins <- 100
cut_bin <- ceiling(0.80 * n_bins)

ord_cells <- colnames(mac)[order(mac$SenMayo_AUCell, na.last = TRUE)]

bin_df <- data.frame(
  cell = ord_cells,
  order_id = seq_along(ord_cells)
) %>%
  mutate(
    bin = cut(
      order_id,
      breaks = n_bins,
      labels = FALSE,
      include.lowest = TRUE
    ),
    SenMayo_AUCell = mac$SenMayo_AUCell[cell]
  )

# ============================================================
# 3. 通路标签（建议用缩短版，图更协调）
# ============================================================

pathway_label_map <- c(
  "HALLMARK_P53_PATHWAY" =
    "p53 pathway",
  
  "GOBP_CELLULAR_RESPONSE_TO_DNA_DAMAGE_STIMULUS" =
    "Cellular response to DNA damage",
  
  "GOBP_SIGNAL_TRANSDUCTION_IN_RESPONSE_TO_DNA_DAMAGE" =
    "DNA damage signal transduction",
  
  "GOBP_DNA_DAMAGE_RESPONSE_SIGNAL_TRANSDUCTION_BY_P53_CLASS_MEDIATOR" =
    "p53-mediated DNA damage signaling",
  
  "GOBP_DNA_DAMAGE_INDUCED_PROTEIN_PHOSPHORYLATION" =
    "DNA damage-induced phosphorylation",
  
  "GOBP_POSITIVE_REGULATION_OF_RESPONSE_TO_DNA_DAMAGE_STIMULUS" =
    "Positive regulation of DNA damage response",
  
  "GOBP_MITOTIC_G2_DNA_DAMAGE_CHECKPOINT_SIGNALING" =
    "Mitotic G2 DNA damage checkpoint",
  
  "REACTOME_G1_S_DNA_DAMAGE_CHECKPOINTS" =
    "G1/S DNA damage checkpoints",
  
  "REACTOME_G2_M_DNA_DAMAGE_CHECKPOINT" =
    "G2/M DNA damage checkpoint",
  
  "REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE" =
    "DNA damage / telomere stress-induced senescence"
)

pathway_order_use <- c(
  "p53 pathway",
  "Cellular response to DNA damage",
  "DNA damage signal transduction",
  "p53-mediated DNA damage signaling",
  "DNA damage-induced phosphorylation",
  "Positive regulation of DNA damage response",
  "Mitotic G2 DNA damage checkpoint",
  "G1/S DNA damage checkpoints",
  "G2/M DNA damage checkpoint",
  "DNA damage / telomere stress-induced senescence"
)

# ============================================================
# 4. 生成热图数据
# ============================================================

auc_long_dna_plot <- as.data.frame(auc_mat_plot) %>%
  rownames_to_column("pathway") %>%
  pivot_longer(
    cols = -pathway,
    names_to = "cell",
    values_to = "score"
  ) %>%
  left_join(bin_df, by = "cell") %>%
  mutate(
    pathway_label = pathway_label_map[pathway]
  ) %>%
  filter(!is.na(pathway_label)) %>%
  group_by(pathway, pathway_label, bin) %>%
  summarise(
    mean_score = mean(score, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(pathway_label) %>%
  mutate(
    row_scaled_mean = as.numeric(scale(mean_score)),
    row_scaled_mean = pmax(pmin(row_scaled_mean, 2), -2)
  ) %>%
  ungroup()

auc_long_dna_plot$row_scaled_mean[is.na(auc_long_dna_plot$row_scaled_mean)] <- 0

auc_long_dna_plot <- auc_long_dna_plot %>%
  mutate(
    pathway_label = factor(pathway_label, levels = rev(pathway_order_use)),
    y_id = as.numeric(pathway_label)
  )

n_pathway <- length(pathway_order_use)

# ============================================================
# 5. 画热图
# ============================================================

p_dna_heatmap_all <- ggplot() +
  
  annotate(
    "rect",
    xmin = 0.5,
    xmax = cut_bin + 0.5,
    ymin = n_pathway + 0.55,
    ymax = n_pathway + 0.90,
    fill = "#E9DEC8",
    color = NA
  ) +
  
  annotate(
    "rect",
    xmin = cut_bin + 0.5,
    xmax = n_bins + 0.5,
    ymin = n_pathway + 0.55,
    ymax = n_pathway + 0.90,
    fill = "#63A6D9",
    color = NA
  ) +
  
  annotate(
    "text",
    x = cut_bin / 2,
    y = n_pathway + 1.08,
    label = "Bottom 80%",
    size = 4.0,
    fontface = "bold"
  ) +
  
  annotate(
    "text",
    x = cut_bin + (n_bins - cut_bin) / 2,
    y = n_pathway + 1.08,
    label = "Top 20%",
    size = 4.0,
    fontface = "bold"
  ) +
  
  geom_tile(
    data = auc_long_dna_plot,
    aes(x = bin, y = y_id, fill = row_scaled_mean),
    width = 1,
    height = 0.88,
    color = NA
  ) +
  
  geom_vline(
    xintercept = cut_bin + 0.5,
    linetype = "dashed",
    linewidth = 0.6,
    color = "black"
  ) +
  
  scale_fill_gradient2(
    low = "#3A6F95",
    mid = "#F3EFE8",
    high = "#B24A53",
    midpoint = 0,
    limits = c(-2, 2),
    name = "Row-scaled\nmean score"
  ) +
  
  scale_y_continuous(
    breaks = seq_len(n_pathway),
    labels = rev(pathway_order_use),
    expand = expansion(mult = c(0.02, 0.14))
  ) +
  
  scale_x_continuous(
    limits = c(0.5, n_bins + 0.5),
    expand = c(0, 0)
  ) +
  
  labs(
    title = "DNA damage response pathway activities ordered by SenMayo score",
    x = "Macrophage/TAM-like cells ordered by SenMayo AUCell score and grouped into 100 bins",
    y = NULL
  ) +
  
  coord_cartesian(
    ylim = c(0.5, n_pathway + 1.22),
    clip = "off"
  ) +
  
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14,
      margin = margin(b = 8)
    ),
    axis.title.x = element_text(
      face = "bold",
      size = 10.5,
      margin = margin(t = 8)
    ),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(
      face = "bold",
      color = "black",
      size = 8.8
    ),
    axis.line = element_blank(),
    axis.ticks.y = element_blank(),
    legend.title = element_text(
      face = "bold",
      size = 10
    ),
    legend.text = element_text(size = 9),
    legend.key.height = unit(0.45, "cm"),
    legend.key.width = unit(0.35, "cm"),
    plot.margin = margin(t = 18, r = 18, b = 15, l = 10)
  )

print(p_dna_heatmap_all)