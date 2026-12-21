

# ============================================================
# Recurrent vs Primary senescence comparison within 3 myeloid subtypes
# Cell-pool analysis only
# No sample-level / no pair-level analysis
# No saving; display only
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

DefaultAssay(myeloid15) <- "RNA"

# ------------------------------------------------------------
# 1. Basic checks
# ------------------------------------------------------------

required_meta <- c(
  "myeloid_major_anno_new",
  "progression",
  "SenMayo_AUCell",
  "SenMayo_high"
)

missing_meta <- setdiff(required_meta, colnames(myeloid15@meta.data))

if (length(missing_meta) > 0) {
  stop("Missing metadata columns: ", paste(missing_meta, collapse = ", "))
}

required_genes <- c("CDKN1A", "CDKN2A")
missing_genes <- setdiff(required_genes, rownames(myeloid15))

if (length(missing_genes) > 0) {
  stop("Missing genes in myeloid15: ", paste(missing_genes, collapse = ", "))
}

# ------------------------------------------------------------
# 2. Prepare analysis dataframe
# ------------------------------------------------------------

sen_df <- FetchData(
  myeloid15,
  vars = c(
    "myeloid_major_anno_new",
    "progression",
    "SenMayo_AUCell",
    "SenMayo_high",
    "CDKN1A",
    "CDKN2A"
  )
) %>%
  filter(
    myeloid_major_anno_new %in% c(
      "Microglia-like",
      "Monocyte-like",
      "Macrophage/TAM-like"
    ),
    progression %in% c("Primary", "Recurrent"),
    !is.na(SenMayo_AUCell),
    !is.na(SenMayo_high)
  ) %>%
  mutate(
    myeloid_major_anno_new = factor(
      myeloid_major_anno_new,
      levels = c(
        "Microglia-like",
        "Monocyte-like",
        "Macrophage/TAM-like"
      )
    ),
    progression = factor(
      progression,
      levels = c("Primary", "Recurrent")
    ),
    SenMayo_high = as.logical(SenMayo_high),
    SenMayo_state = ifelse(SenMayo_high, "SenMayo-high", "SenMayo-low"),
    SenMayo_state = factor(
      SenMayo_state,
      levels = c("SenMayo-low", "SenMayo-high")
    )
  )

cat("\n===== Cell counts by myeloid subtype and progression =====\n")
print(table(sen_df$myeloid_major_anno_new, sen_df$progression))

# ============================================================
# Part A. SenMayo_AUCell: Recurrent vs Primary within each subtype
# ============================================================
# ============================================================
# Relative SenMayo violin plot
# Each subtype is centered by its own Primary median
# 展示“相对变化”，不是绝对值
# ============================================================
# ============================================================
# Primary-normalized relative SenMayo plot
# Each subtype is centered and scaled by its own Primary cells
# y-axis = relative score, not raw SenMayo AUCell value
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

progression_cols <- c(
  "Primary"   = "#C9C7E2",
  "Recurrent" = "#B8DDDD"
)

# ------------------------------------------------------------
# 0. Recurrent vs Primary statistics for each myeloid subtype
#    Tests are performed on the raw SenMayo_AUCell values.
#    BH correction is applied across the three subtype comparisons.
# ------------------------------------------------------------

senmayo_wilcox_stats <- do.call(
  rbind,
  lapply(levels(sen_df$myeloid_major_anno_new), function(ct) {
    x <- sen_df %>%
      filter(myeloid_major_anno_new == ct)

    primary_values <- x$SenMayo_AUCell[x$progression == "Primary"]
    recurrent_values <- x$SenMayo_AUCell[x$progression == "Recurrent"]

    wt <- wilcox.test(
      recurrent_values,
      primary_values,
      exact = FALSE
    )

    data.frame(
      myeloid_subtype = ct,
      n_primary = length(primary_values),
      n_recurrent = length(recurrent_values),
      mean_primary = mean(primary_values, na.rm = TRUE),
      mean_recurrent = mean(recurrent_values, na.rm = TRUE),
      median_primary = median(primary_values, na.rm = TRUE),
      median_recurrent = median(recurrent_values, na.rm = TRUE),
      p_value = wt$p.value,
      stringsAsFactors = FALSE
    )
  })
)

senmayo_wilcox_stats$p_adj_BH <- p.adjust(
  senmayo_wilcox_stats$p_value,
  method = "BH"
)

cat("\n===== SenMayo Recurrent vs Primary by myeloid subtype =====\n")
print(senmayo_wilcox_stats, row.names = FALSE)

# ------------------------------------------------------------
# 1. 用每个亚群 Primary 的 mean 和 sd 做标准化
# ------------------------------------------------------------

primary_ref_z <- sen_df %>%
  filter(progression == "Primary") %>%
  group_by(myeloid_major_anno_new) %>%
  summarise(
    primary_mean = mean(SenMayo_AUCell, na.rm = TRUE),
    primary_sd   = sd(SenMayo_AUCell, na.rm = TRUE),
    .groups = "drop"
  )

sen_df_z <- sen_df %>%
  left_join(primary_ref_z, by = "myeloid_major_anno_new") %>%
  mutate(
    SenMayo_relative = (SenMayo_AUCell - primary_mean) / primary_sd
  )

# ------------------------------------------------------------
# 2. 计算每个亚群 Recurrent 相对 Primary 的 mean shift
#    Primary 标准化后均值约等于 0
# ------------------------------------------------------------

delta_z_df <- sen_df_z %>%
  group_by(myeloid_major_anno_new, progression) %>%
  summarise(
    mean_relative = mean(SenMayo_relative, na.rm = TRUE),
    median_relative = median(SenMayo_relative, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = progression,
    values_from = c(mean_relative, median_relative)
  ) %>%
  mutate(
    delta_mean_z = mean_relative_Recurrent - mean_relative_Primary,
    delta_label = paste0("Mean shift = ", sprintf("%+.2f", delta_mean_z), " SD")
  )

# ------------------------------------------------------------
# 3. p 值标注：统计仍然用原始 SenMayo_AUCell 的 Wilcoxon 结果
# ------------------------------------------------------------

p_label_df <- senmayo_wilcox_stats %>%
  mutate(
    myeloid_major_anno_new = factor(
      myeloid_subtype,
      levels = c("Microglia-like", "Monocyte-like", "Macrophage/TAM-like")
    ),
    p_label = ifelse(
      is.na(p_adj_BH),
      "BH p = NA",
      ifelse(
        p_adj_BH < 0.001,
        "BH p < 0.001",
        paste0("BH p = ", signif(p_adj_BH, 3))
      )
    )
  ) %>%
  select(myeloid_major_anno_new, p_label) %>%
  left_join(
    delta_z_df %>% select(myeloid_major_anno_new, delta_label),
    by = "myeloid_major_anno_new"
  )

# ------------------------------------------------------------
# 4. 为每个 facet 设置标注位置
# ------------------------------------------------------------

anno_pos <- sen_df_z %>%
  group_by(myeloid_major_anno_new) %>%
  summarise(
    y_top = quantile(SenMayo_relative, 0.995, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    y_p = y_top * 0.95,
    y_delta = y_top * 0.82
  )

p_label_df <- p_label_df %>%
  left_join(anno_pos, by = "myeloid_major_anno_new")

# ------------------------------------------------------------
# 5. 画图
# ------------------------------------------------------------

p_senmayo_vln_prog_relative <- ggplot(
  sen_df_z,
  aes(x = progression, y = SenMayo_relative, fill = progression)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey55",
    linewidth = 0.6
  ) +
  geom_violin(
    width = 0.82,
    trim = FALSE,
    scale = "width",
    color = "#333333",
    linewidth = 0.75,
    alpha = 0.95
  ) +
  geom_boxplot(
    width = 0.13,
    outlier.shape = NA,
    fill = "white",
    color = "#4A4A4A",
    linewidth = 0.4
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 21,
    size = 2.4,
    fill = "black",
    color = "black"
  ) +
  facet_wrap(
    ~ myeloid_major_anno_new,
    nrow = 1,
    scales = "free_y"
  ) +
  geom_text(
    data = p_label_df,
    aes(
      x = 1.5,
      y = y_p,
      label = p_label
    ),
    inherit.aes = FALSE,
    size = 4.5,
    fontface = "bold"
  ) +
  geom_text(
    data = p_label_df,
    aes(
      x = 1.5,
      y = y_delta,
      label = delta_label
    ),
    inherit.aes = FALSE,
    size = 4.2,
    color = "#444444"
  ) +
  scale_fill_manual(values = progression_cols) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 15) +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_text(face = "bold", size = 18),
    axis.text.x = element_text(
      angle = 35,
      hjust = 1,
      face = "bold",
      color = "black",
      size = 12
    ),
    axis.text.y = element_text(
      color = "black",
      size = 11
    ),
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 15
    ),
    legend.position = "none",
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 20
    ),
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 10
    ),
    panel.spacing = unit(1.0, "lines"),
    plot.margin = margin(12, 12, 12, 12)
  ) +
  labs(
    title = "Relative SenMayo change in Primary and Recurrent myeloid subtypes",
    subtitle = "Each subtype is centered and scaled to its own Primary cells",
    y = "Primary-normalized relative SenMayo score"
  )

print(p_senmayo_vln_prog_relative)
# ============================================================
# Part B. Relative SenMayo-high fraction
# Use existing global SenMayo_high definition
# SenMayo_high was defined as all-cell top 20% SenMayo_AUCell
# Primary of each subtype is set to 1
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ------------------------------------------------------------
# 1. Check existing SenMayo_high
# ------------------------------------------------------------

if (!"SenMayo_high" %in% colnames(myeloid15@meta.data)) {
  stop("SenMayo_high not found in myeloid15 metadata. Please make sure myeloid15 was subset from gse after SenMayo_high was calculated.")
}

if (!"myeloid_major_anno_new" %in% colnames(myeloid15@meta.data)) {
  stop("myeloid_major_anno_new not found. Please run the updated myeloid annotation first.")
}

# ------------------------------------------------------------
# 2. Prepare dataframe
# ------------------------------------------------------------

sen_df_partB <- myeloid15@meta.data %>%
  filter(
    myeloid_major_anno_new %in% c(
      "Microglia-like",
      "Monocyte-like",
      "Macrophage/TAM-like"
    ),
    progression %in% c("Primary", "Recurrent"),
    !is.na(SenMayo_high)
  ) %>%
  mutate(
    myeloid_major_anno_new = factor(
      myeloid_major_anno_new,
      levels = c(
        "Microglia-like",
        "Monocyte-like",
        "Macrophage/TAM-like"
      )
    ),
    progression = factor(
      progression,
      levels = c("Primary", "Recurrent")
    )
  )

# Robustly convert SenMayo_high to logical
if (!is.logical(sen_df_partB$SenMayo_high)) {
  sen_df_partB$SenMayo_high <- as.character(sen_df_partB$SenMayo_high) %in% c(
    "TRUE", "True", "true", "1", "SenMayo-high", "high", "High"
  )
}

cat("\n===== Cell counts by myeloid subtype and progression =====\n")
print(table(sen_df_partB$myeloid_major_anno_new, sen_df_partB$progression))

cat("\n===== SenMayo_high TRUE/FALSE counts =====\n")
print(table(sen_df_partB$myeloid_major_anno_new, sen_df_partB$progression, sen_df_partB$SenMayo_high))

# ------------------------------------------------------------
# 3. Absolute SenMayo-high fraction
# ------------------------------------------------------------

senmayo_high_abs <- sen_df_partB %>%
  group_by(myeloid_major_anno_new, progression) %>%
  summarise(
    n_cells = n(),
    n_high = sum(SenMayo_high, na.rm = TRUE),
    n_low = sum(!SenMayo_high, na.rm = TRUE),
    frac_high = n_high / n_cells,
    pct_high = frac_high * 100,
    .groups = "drop"
  )

cat("\n===== Absolute SenMayo-high fraction using global all-cell top 20% threshold =====\n")
print(senmayo_high_abs)

# ------------------------------------------------------------
# 4. Relative SenMayo-high fraction
# Each subtype Primary fraction = 1
# ------------------------------------------------------------

primary_frac <- senmayo_high_abs %>%
  filter(progression == "Primary") %>%
  select(
    myeloid_major_anno_new,
    primary_frac_high = frac_high,
    primary_pct_high = pct_high
  )

senmayo_high_rel <- senmayo_high_abs %>%
  left_join(primary_frac, by = "myeloid_major_anno_new") %>%
  mutate(
    relative_fraction = frac_high / primary_frac_high,
    relative_percent_change = (relative_fraction - 1) * 100
  )

cat("\n===== Relative SenMayo-high fraction: Primary of each subtype = 1 =====\n")
print(senmayo_high_rel)

# ------------------------------------------------------------
# 5. Fisher test within each subtype
# Recurrent vs Primary
# Odds ratio > 1 means Recurrent has higher SenMayo-high fraction
# ------------------------------------------------------------

senmayo_high_fisher_stats <- do.call(rbind, lapply(
  levels(sen_df_partB$myeloid_major_anno_new),
  function(ct) {
    
    x <- sen_df_partB %>%
      filter(myeloid_major_anno_new == ct)
    
    p_high <- sum(x$progression == "Primary" & x$SenMayo_high, na.rm = TRUE)
    p_low  <- sum(x$progression == "Primary" & !x$SenMayo_high, na.rm = TRUE)
    r_high <- sum(x$progression == "Recurrent" & x$SenMayo_high, na.rm = TRUE)
    r_low  <- sum(x$progression == "Recurrent" & !x$SenMayo_high, na.rm = TRUE)
    
    tab <- matrix(
      c(r_high, r_low, p_high, p_low),
      nrow = 2,
      byrow = TRUE
    )
    
    rownames(tab) <- c("Recurrent", "Primary")
    colnames(tab) <- c("SenMayo_high", "SenMayo_low")
    
    ft <- fisher.test(tab)
    
    primary_pct <- p_high / (p_high + p_low) * 100
    recurrent_pct <- r_high / (r_high + r_low) * 100
    
    data.frame(
      myeloid_subtype = ct,
      n_primary = p_high + p_low,
      n_recurrent = r_high + r_low,
      primary_high_n = p_high,
      recurrent_high_n = r_high,
      primary_high_pct = primary_pct,
      recurrent_high_pct = recurrent_pct,
      delta_pct_point_recurrent_minus_primary = recurrent_pct - primary_pct,
      relative_fold_recurrent_vs_primary = recurrent_pct / primary_pct,
      relative_percent_change = (recurrent_pct / primary_pct - 1) * 100,
      odds_ratio_recurrent_vs_primary = as.numeric(ft$estimate),
      p_value = ft$p.value
    )
  }
))

senmayo_high_fisher_stats$p_adj_BH <- p.adjust(
  senmayo_high_fisher_stats$p_value,
  method = "BH"
)

senmayo_high_fisher_stats <- senmayo_high_fisher_stats %>%
  mutate(
    p_label = case_when(
      is.na(p_adj_BH) ~ "BH p = NA",
      p_adj_BH < 0.001 ~ "BH p < 0.001",
      TRUE ~ paste0("BH p = ", signif(p_adj_BH, 3))
    ),
    fold_label = paste0(
      "Fold = ",
      sprintf("%.2f", relative_fold_recurrent_vs_primary)
    ),
    change_label = ifelse(
      relative_percent_change >= 0,
      paste0("+", sprintf("%.1f", relative_percent_change), "%"),
      paste0(sprintf("%.1f", relative_percent_change), "%")
    )
  )

cat("\n===== Fisher statistics: SenMayo-high fraction, Recurrent vs Primary =====\n")
print(senmayo_high_fisher_stats, row.names = FALSE)

# ------------------------------------------------------------
# 6. Plot relative SenMayo-high fraction
# ------------------------------------------------------------

progression_cols <- c(
  "Primary"   = "#C9C7E2",
  "Recurrent" = "#B8DDDD"
)

plot_df <- senmayo_high_rel %>%
  left_join(
    senmayo_high_fisher_stats %>%
      select(
        myeloid_subtype,
        p_label,
        fold_label,
        change_label
      ),
    by = c("myeloid_major_anno_new" = "myeloid_subtype")
  )

recurrent_label_df <- plot_df %>%
  filter(progression == "Recurrent")

p_partB_relative <- ggplot(
  plot_df,
  aes(
    x = myeloid_major_anno_new,
    y = relative_fraction,
    fill = progression
  )
) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    color = "grey50",
    linewidth = 0.7
  ) +
  geom_col(
    position = position_dodge(width = 0.72),
    width = 0.62,
    color = "white",
    linewidth = 0.35,
    alpha = 0.95
  ) +
  geom_text(
    data = recurrent_label_df,
    aes(
      y = relative_fraction + 0.045,
      label = change_label
    ),
    position = position_dodge(width = 0.72),
    size = 4.5,
    fontface = "bold",
    color = "#444444"
  ) +
  geom_text(
    data = recurrent_label_df,
    aes(
      y = 1.36,
      label = p_label
    ),
    inherit.aes = FALSE,
    x = as.numeric(recurrent_label_df$myeloid_major_anno_new),
    size = 4.3,
    fontface = "bold"
  ) +
  scale_fill_manual(values = progression_cols, name = "Progression") +
  scale_y_continuous(
    limits = c(0, 1.45),
    breaks = c(0, 0.5, 1.0, 1.25),
    labels = c("0", "0.5", "1.0", "1.25"),
    expand = expansion(mult = c(0, 0.02))
  ) +
  theme_classic(base_size = 15) +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_text(face = "bold", size = 19),
    axis.text.x = element_text(
      angle = 35,
      hjust = 1,
      face = "bold",
      color = "black",
      size = 14
    ),
    axis.text.y = element_text(
      color = "black",
      size = 14
    ),
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1),
    legend.title = element_text(face = "bold", size = 16),
    legend.text = element_text(size = 14),
    legend.position = "right",
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 22
    ),
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 12
    ),
    plot.margin = margin(10, 14, 10, 10)
  ) +
  labs(
    title = "Relative SenMayo-high fraction in Primary and Recurrent myeloid subtypes",
    subtitle = "SenMayo-high was defined by the global all-cell top 20% threshold; each subtype Primary fraction = 1",
    y = "Relative SenMayo-high fraction\n(Primary = 1)"
  )

print(p_partB_relative)
# ============================================================
# Part C. CDKN1A / CDKN2A expression: Recurrent vs Primary
# ============================================================

cdkn_long <- sen_df %>%
  select(
    myeloid_major_anno_new,
    progression,
    CDKN1A,
    CDKN2A
  ) %>%
  pivot_longer(
    cols = c("CDKN1A", "CDKN2A"),
    names_to = "gene",
    values_to = "expression"
  ) %>%
  mutate(
    gene = factor(gene, levels = c("CDKN1A", "CDKN2A")),
    positive = expression > 0
  )

cdkn_expression_summary <- cdkn_long %>%
  group_by(myeloid_major_anno_new, progression, gene) %>%
  summarise(
    n_cells = n(),
    mean_expression = mean(expression, na.rm = TRUE),
    median_expression = median(expression, na.rm = TRUE),
    pct_positive = mean(positive, na.rm = TRUE) * 100,
    .groups = "drop"
  )

cat("\n===== CDKN1A/CDKN2A expression summary by subtype and progression =====\n")
print(cdkn_expression_summary)

cdkn_expression_wilcox_stats <- do.call(rbind, lapply(levels(cdkn_long$myeloid_major_anno_new), function(ct) {
  
  do.call(rbind, lapply(levels(cdkn_long$gene), function(g) {
    
    x <- cdkn_long %>%
      filter(myeloid_major_anno_new == ct, gene == g)
    
    pdat <- x$expression[x$progression == "Primary"]
    rdat <- x$expression[x$progression == "Recurrent"]
    
    if (length(pdat) > 1 && length(rdat) > 1) {
      wt <- wilcox.test(rdat, pdat, exact = FALSE)
      pval <- wt$p.value
    } else {
      pval <- NA_real_
    }
    
    data.frame(
      myeloid_subtype = ct,
      gene = g,
      n_primary = length(pdat),
      n_recurrent = length(rdat),
      mean_primary = mean(pdat, na.rm = TRUE),
      mean_recurrent = mean(rdat, na.rm = TRUE),
      median_primary = median(pdat, na.rm = TRUE),
      median_recurrent = median(rdat, na.rm = TRUE),
      delta_mean_recurrent_minus_primary =
        mean(rdat, na.rm = TRUE) - mean(pdat, na.rm = TRUE),
      delta_median_recurrent_minus_primary =
        median(rdat, na.rm = TRUE) - median(pdat, na.rm = TRUE),
      p_value = pval
    )
  }))
}))

cdkn_expression_wilcox_stats$p_adj_BH <- p.adjust(
  cdkn_expression_wilcox_stats$p_value,
  method = "BH"
)

cat("\n===== CDKN1A/CDKN2A expression Recurrent vs Primary Wilcoxon stats =====\n")
print(cdkn_expression_wilcox_stats, row.names = FALSE)

# ------------------------------------------------------------
# Plot 3. CDKN1A/CDKN2A dot plot
# Dot size = % positive cells; color = average expression
# ------------------------------------------------------------

p_cdkn_dot_prog <- ggplot(
  cdkn_expression_summary,
  aes(x = progression, y = gene)
) +
  geom_point(
    aes(size = pct_positive, color = mean_expression),
    alpha = 0.95
  ) +
  facet_wrap(
    ~ myeloid_major_anno_new,
    nrow = 1
  ) +
  scale_size(
    range = c(2.5, 12),
    name = "% positive"
  ) +
  scale_color_gradientn(
    colors = c("#F2F2F2", "#F4A582", "#B2182B"),
    name = "Average\nexpression"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 35, hjust = 1, face = "bold", color = "black"),
    axis.text.y = element_text(face = "bold", color = "black"),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 12),
    legend.title = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold")
  ) +
  labs(
    title = "CDKN1A and CDKN2A expression in Primary and Recurrent myeloid subtypes"
  )

print(p_cdkn_dot_prog)

# ============================================================











library(dplyr)
library(ggplot2)

#=============================
# 1. 提取髓系中 SenMayo_high 细胞
#=============================

# 确保用的是你现在这个三分类注释
table(myeloid15$myeloid_major_anno_new, useNA = "ifany")
table(myeloid15$SenMayo_high, useNA = "ifany")

sen_myeloid_df <- myeloid15@meta.data %>%
  filter(
    myeloid_major_anno_new %in% c("Microglia-like", "Monocyte-like", "Macrophage/TAM-like"),
    SenMayo_high == TRUE
  ) %>%
  mutate(
    myeloid_major_anno_new = factor(
      myeloid_major_anno_new,
      levels = c("Microglia-like", "Monocyte-like", "Macrophage/TAM-like")
    )
  )

#=============================
# 2. 统计数量和比例
#=============================

sen_myeloid_summary <- sen_myeloid_df %>%
  count(myeloid_major_anno_new, name = "n_cells") %>%
  mutate(
    proportion = n_cells / sum(n_cells),
    percent = proportion * 100,
    label = paste0(myeloid_major_anno_new, "\n", n_cells, " cells\n", sprintf("%.1f%%", percent))
  )

cat("===== 髓系中被定义为衰老细胞的总数 =====\n")
cat(nrow(sen_myeloid_df), "\n\n")

cat("===== 这些衰老髓系细胞来自三个亚群的构成 =====\n")
print(sen_myeloid_summary)

#=============================
# 3. 画饼图
#=============================

pie_cols <- c(
  "Microglia-like" = "#A9C8D8",
  "Monocyte-like" = "#E6A57E",
  "Macrophage/TAM-like" = "#8FC9A8"
)

# 定义输出文件夹路径
out_dir <- "/home/sjq/GSE174554 30v30/results/figures"
# 不存在则自动创建目录
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

# 绘图代码
p_pie <- ggplot(sen_myeloid_summary, aes(x = "", y = n_cells, fill = myeloid_major_anno_new)) +
  geom_col(width = 1, color = "white", linewidth = 0.8) +
  coord_polar(theta = "y") +
  geom_text(
    aes(label = label),
    position = position_stack(vjust = 0.5),
    size = 5,
    fontface = "bold",
    color = "black",
    lineheight = 1.0
  ) +
  scale_fill_manual(values = pie_cols, name = "Myeloid subtype") +
  theme_void(base_size = 16) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 22),
    plot.subtitle = element_text(hjust = 0.5, size = 13),
    legend.title = element_text(face = "bold", size = 15),
    legend.text = element_text(size = 13)
  ) +
  labs(
    title = "Composition of senescent cells in myeloid compartment",
    subtitle = paste0("Total senescent myeloid cells = ", nrow(sen_myeloid_df))
  )

print(p_pie)

# 拼接完整文件路径
pdf_path <- file.path(out_dir, "Composition of senescent cells in myeloid compartment.pdf")

# 保存PDF，可自行调整宽高
ggsave(
  filename = pdf_path,
  plot = p_pie,
  width = 10,
  height = 9,
  device = "pdf"
)

cat("图片已保存至：", pdf_path, "\n")








# ============================================================
# The unused SenMayo-high tSNE overlay and the superseded myeloid CDKN-high
# exploratory block were removed. The manuscript uses the all-cell top 2%
# CDKN1A/CDKN2A analysis below.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(tibble)
  library(patchwork)
})

# ============================================================
# All-cell tSNE: CDKN1A/CDKN2A top 2% expressing cells
# CDKN1A-high = red
# CDKN2A-high = blue
# Others = gray
# Plus cell-type composition pie charts
# ============================================================

DefaultAssay(gse) <- "RNA"

# ------------------------------------------------------------
# 1. 选择所有细胞对象中的 tSNE reduction
# ------------------------------------------------------------

cat("\n===== Available reductions in gse =====\n")
print(Reductions(gse))

tsne_use <- if ("tsne" %in% Reductions(gse)) {
  "tsne"
} else if ("tsne.dims15" %in% Reductions(gse)) {
  "tsne.dims15"
} else if ("tsne.dims30" %in% Reductions(gse)) {
  "tsne.dims30"
} else {
  stop("gse 中没有找到 tSNE reduction，请先确认 Reductions(gse) 里 tSNE 的名字。")
}

cat("\nUsing tSNE reduction:", tsne_use, "\n")

# ------------------------------------------------------------
# 2. 提取 tSNE 坐标 + CDKN1A/CDKN2A 表达
# ------------------------------------------------------------

emb_all <- as.data.frame(Embeddings(gse, reduction = tsne_use)[, 1:2]) %>%
  rownames_to_column("cell")

colnames(emb_all)[2:3] <- c("tSNE_1", "tSNE_2")

expr_all <- FetchData(
  gse,
  vars = c("CDKN1A", "CDKN2A", "celltype_final")
) %>%
  rownames_to_column("cell")

plot_df_all <- emb_all %>%
  left_join(expr_all, by = "cell") %>%
  mutate(
    celltype_final = as.character(celltype_final)
  )

# ------------------------------------------------------------
# 3. 按表达量排序，取前 2% 细胞
# 注意：这里不是 quantile cutoff，而是严格按排序取前 2%
# ------------------------------------------------------------

top_prop <- 0.02
n_top <- ceiling(nrow(plot_df_all) * top_prop)

cdkn1a_top_cells <- plot_df_all %>%
  arrange(desc(CDKN1A)) %>%
  slice_head(n = n_top) %>%
  pull(cell)

cdkn2a_top_cells <- plot_df_all %>%
  arrange(desc(CDKN2A)) %>%
  slice_head(n = n_top) %>%
  pull(cell)

plot_df_all <- plot_df_all %>%
  mutate(
    CDKN1A_top2 = cell %in% cdkn1a_top_cells,
    CDKN2A_top2 = cell %in% cdkn2a_top_cells
  )

# ------------------------------------------------------------
# 4. 打印统计信息
# ------------------------------------------------------------

cat("\n===== Top 2% cell number =====\n")
cat("Total cells:", nrow(plot_df_all), "\n")
cat("Top 2% n:", n_top, "\n")

cat("\n===== CDKN1A top 2% expression range =====\n")
print(summary(plot_df_all$CDKN1A[plot_df_all$CDKN1A_top2]))

cat("\n===== CDKN2A top 2% expression range =====\n")
print(summary(plot_df_all$CDKN2A[plot_df_all$CDKN2A_top2]))

cat("\n===== Overlap between CDKN1A top 2% and CDKN2A top 2% =====\n")
cat(sum(plot_df_all$CDKN1A_top2 & plot_df_all$CDKN2A_top2), "\n")

# ------------------------------------------------------------
# 5. 细胞类型顺序和颜色
# ------------------------------------------------------------

if (!exists("celltype_order")) {
  celltype_order <- c(
    "Tumor",
    "Oligodendrocyte",
    "Myeloid",
    "Mesenchymal",
    "Astrocyte",
    "Neuron",
    "T_cell",
    "Unknown"
  )
}

if (!exists("celltype_cols")) {
  celltype_cols <- c(
    "Tumor"           = "#AFA2D5",
    "Oligodendrocyte" = "#80B8D1",
    "Myeloid"         = "#7DC3C2",
    "Mesenchymal"     = "#88C9AA",
    "Astrocyte"       = "#C6DB72",
    "Neuron"          = "#D29BC0",
    "T_cell"          = "#E6B98C",
    "Unknown"         = "#B8B8B8"
  )
}

plot_df_all$celltype_final <- factor(
  plot_df_all$celltype_final,
  levels = celltype_order
)

# ------------------------------------------------------------
# 6. tSNE 作图函数
# ------------------------------------------------------------

plot_gene_top2_tsne <- function(df, high_col, gene_name, highlight_color) {
  
  df_bg <- df %>% filter(!.data[[high_col]])
  df_hi <- df %>% filter(.data[[high_col]])
  
  ggplot() +
    geom_point(
      data = df_bg,
      aes(x = tSNE_1, y = tSNE_2),
      color = "grey76",
      size = 0.45,
      alpha = 0.75,
      shape = 16,
      stroke = 0
    ) +
    geom_point(
      data = df_hi,
      aes(x = tSNE_1, y = tSNE_2),
      color = highlight_color,
      size = 0.75,
      alpha = 0.95,
      shape = 16,
      stroke = 0
    ) +
    labs(
      title = paste0(gene_name, " top 2% expressing cells"),
      subtitle = paste0("Highlighted cells: n = ", sum(df[[high_col]], na.rm = TRUE)),
      x = "tSNE_1",
      y = "tSNE_2"
    ) +
    theme_classic(base_size = 15) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      axis.title = element_text(face = "bold", size = 16),
      axis.text = element_text(color = "black", size = 11),
      axis.line = element_line(linewidth = 1.0),
      axis.ticks = element_line(linewidth = 1.0)
    )
}

# ------------------------------------------------------------
# 7. 画 tSNE 图
# ------------------------------------------------------------

p_cdkn1a_top2 <- plot_gene_top2_tsne(
  df = plot_df_all,
  high_col = "CDKN1A_top2",
  gene_name = "CDKN1A",
  highlight_color = "#C65A5A"
)

p_cdkn2a_top2 <- plot_gene_top2_tsne(
  df = plot_df_all,
  high_col = "CDKN2A_top2",
  gene_name = "CDKN2A",
  highlight_color = "#3F6FA8"
)

p_cdkn_top2_all_tsne <- p_cdkn1a_top2 + p_cdkn2a_top2 +
  plot_layout(ncol = 2) +
  plot_annotation(
    title = "CDKN1A and CDKN2A top 2% expressing cells on all-cell tSNE",
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 21)
    )
  )

print(p_cdkn_top2_all_tsne)

# ------------------------------------------------------------
# 8. 计算细胞类型构成
# ------------------------------------------------------------

cdkn1a_top2_celltype <- plot_df_all %>%
  filter(CDKN1A_top2) %>%
  count(celltype_final, name = "n_cells") %>%
  mutate(
    percent = n_cells / sum(n_cells) * 100,
    label = ifelse(
      percent >= 3,
      paste0(celltype_final, "\n", sprintf("%.1f%%", percent)),
      ""
    )
  ) %>%
  arrange(celltype_final)

cdkn2a_top2_celltype <- plot_df_all %>%
  filter(CDKN2A_top2) %>%
  count(celltype_final, name = "n_cells") %>%
  mutate(
    percent = n_cells / sum(n_cells) * 100,
    label = ifelse(
      percent >= 3,
      paste0(celltype_final, "\n", sprintf("%.1f%%", percent)),
      ""
    )
  ) %>%
  arrange(celltype_final)

cat("\n===== CDKN1A top 2% cells by cell type =====\n")
print(cdkn1a_top2_celltype)

cat("\n===== CDKN2A top 2% cells by cell type =====\n")
print(cdkn2a_top2_celltype)

# ------------------------------------------------------------
# 9. 饼图函数
# ------------------------------------------------------------

plot_celltype_pie <- function(df, title_text) {
  
  ggplot(
    df,
    aes(x = "", y = percent, fill = celltype_final)
  ) +
    geom_col(
      width = 1,
      color = "white",
      linewidth = 0.45
    ) +
    coord_polar(theta = "y") +
    geom_text(
      aes(label = label),
      position = position_stack(vjust = 0.5),
      size = 3.8,
      fontface = "bold",
      color = "black",
      lineheight = 0.95
    ) +
    scale_fill_manual(
      values = celltype_cols,
      drop = FALSE,
      name = "Cell type"
    ) +
    theme_void(base_size = 14) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 17),
      legend.title = element_blank(),
      legend.text = element_text(size = 11)
    ) +
    ggtitle(title_text)
}

# ------------------------------------------------------------
# 10. 画细胞类型占比饼图
# ------------------------------------------------------------

p_cdkn1a_pie <- plot_celltype_pie(
  cdkn1a_top2_celltype,
  "Cell-type composition of CDKN1A top 2% cells"
)

p_cdkn2a_pie <- plot_celltype_pie(
  cdkn2a_top2_celltype,
  "Cell-type composition of CDKN2A top 2% cells"
)

p_cdkn_top2_pies <- p_cdkn1a_pie + p_cdkn2a_pie +
  plot_layout(ncol = 2)

print(p_cdkn_top2_pies)

fig_dir <- "/home/sjq/GSE174554 30v30/results/figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

ggsave(
  filename = file.path(fig_dir, "All_cells_tSNE_CDKN1A_CDKN2A_top2.pdf"),
  plot = p_cdkn_top2_all_tsne,
  width = 11,
  height = 5.8,
  device = "pdf",
  useDingbats = FALSE
)

ggsave(
  filename = file.path(fig_dir, "CDKN1A_CDKN2A_top2_celltype_composition_pie.pdf"),
  plot = p_cdkn_top2_pies,
  width = 11,
  height = 5.8,
  device = "pdf",
  useDingbats = FALSE
)
