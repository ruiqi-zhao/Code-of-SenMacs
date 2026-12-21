# ============================================================
# Paired pseudobulk sensitivity analysis
# min_cells = 1 / 5 / 10
# All myeloid and Macrophage/TAM-like
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
})

# ============================================================
# 0. Prepare object
# ============================================================

myeloid <- myeloid15
DefaultAssay(myeloid) <- "RNA"

pair_col <- "pair"
prog_col <- "progression"
score_col <- "SenMayo_AUCell"
celltype_col <- "myeloid_major_anno_new"

# 检查列是否存在
needed_cols <- c(pair_col, prog_col, score_col, celltype_col)

missing_cols <- setdiff(needed_cols, colnames(myeloid@meta.data))

if (length(missing_cols) > 0) {
  stop(paste0("Missing columns: ", paste(missing_cols, collapse = ", ")))
}

cat("\n===== progression table =====\n")
print(table(myeloid@meta.data[[prog_col]], useNA = "ifany"))

cat("\n===== pair x progression table, all myeloid cells =====\n")
print(table(myeloid@meta.data[[pair_col]], myeloid@meta.data[[prog_col]], useNA = "ifany"))

cat("\n===== total pair number in myeloid object =====\n")
print(length(unique(myeloid@meta.data[[pair_col]])))






# ============================================================
# 1. Define objects
# ============================================================

mac <- subset(
  myeloid,
  subset = myeloid_major_anno_new == "Macrophage/TAM-like"
)

DefaultAssay(mac) <- "RNA"

cat("\n===== All myeloid cells =====\n")
print(myeloid)

cat("\n===== Macrophage/TAM-like cells =====\n")
print(mac)

cat("\n===== Macrophage pair x progression table =====\n")
print(table(mac@meta.data[[pair_col]], mac@meta.data[[prog_col]], useNA = "ifany"))


# ============================================================
# 2. Define cutoffs
# 用于计算 SenMayo-high fraction
# mean_score 和 median_score 不受 cutoff 影响
# ============================================================

myeloid_cutoff <- quantile(myeloid$SenMayo_AUCell, 0.80, na.rm = TRUE)
mac_cutoff <- quantile(mac$SenMayo_AUCell, 0.80, na.rm = TRUE)

cat("\n===== SenMayo cutoffs =====\n")
cat("All myeloid cutoff:", myeloid_cutoff, "\n")
cat("Macrophage/TAM-like cutoff:", mac_cutoff, "\n")


# ============================================================
# 3. Pseudobulk helper
# 每个 pair × progression 汇总成一个样本级数值
# ============================================================

make_senescence_pseudobulk_v3 <- function(
    obj,
    pair_col = "pair",
    prog_col = "progression",
    score_col = "SenMayo_AUCell",
    group_name = "Myeloid",
    min_cells = 1,
    high_cutoff = NULL,
    all_expected_pairs = NULL
) {
  
  meta <- obj@meta.data %>%
    as.data.frame() %>%
    tibble::rownames_to_column("cell")
  
  if (is.null(high_cutoff)) {
    high_cutoff <- quantile(meta[[score_col]], 0.80, na.rm = TRUE)
  }
  
  meta2 <- meta %>%
    dplyr::mutate(
      pair_id = as.character(.data[[pair_col]]),
      progression_use = as.character(.data[[prog_col]]),
      progression_use = dplyr::case_when(
        progression_use %in% c("Primary", "primary", "P", "Pri") ~ "Primary",
        progression_use %in% c("Recurrent", "recurrent", "R", "Rec") ~ "Recurrent",
        TRUE ~ progression_use
      ),
      score = as.numeric(.data[[score_col]]),
      senescence_high = score >= high_cutoff
    ) %>%
    dplyr::filter(
      progression_use %in% c("Primary", "Recurrent"),
      !is.na(pair_id),
      !is.na(score),
      is.finite(score)
    )
  
  pb_raw <- meta2 %>%
    dplyr::group_by(pair_id, progression_use) %>%
    dplyr::summarise(
      n_cells = dplyr::n(),
      mean_score = mean(score, na.rm = TRUE),
      median_score = median(score, na.rm = TRUE),
      senescence_high_fraction = mean(senescence_high, na.rm = TRUE) * 100,
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      cell_group = group_name
    )
  
  # 根据 min_cells 过滤
  pb_filtered <- pb_raw %>%
    dplyr::filter(n_cells >= min_cells)
  
  # 只保留 Primary 和 Recurrent 都满足 min_cells 的 pair
  paired_ids <- pb_filtered %>%
    dplyr::distinct(pair_id, progression_use) %>%
    dplyr::group_by(pair_id) %>%
    dplyr::summarise(
      n_progression = dplyr::n_distinct(progression_use),
      .groups = "drop"
    ) %>%
    dplyr::filter(n_progression == 2) %>%
    dplyr::pull(pair_id)
  
  pb_paired <- pb_filtered %>%
    dplyr::filter(pair_id %in% paired_ids) %>%
    dplyr::mutate(
      progression_use = factor(progression_use, levels = c("Primary", "Recurrent"))
    ) %>%
    dplyr::arrange(pair_id, progression_use)
  
  # 记录排除 pair
  if (is.null(all_expected_pairs)) {
    all_expected_pairs <- sort(unique(pb_raw$pair_id))
  }
  
  excluded_pairs <- setdiff(all_expected_pairs, paired_ids)
  
  cat("\n==============================\n")
  cat("Pseudobulk group:", group_name, "\n")
  cat("min_cells:", min_cells, "\n")
  cat("==============================\n")
  cat("High cutoff =", high_cutoff, "\n")
  cat("Raw pseudobulk samples:", nrow(pb_raw), "\n")
  cat("Filtered pseudobulk samples:", nrow(pb_filtered), "\n")
  cat("Paired pairs retained:", length(paired_ids), "\n")
  cat("Pairs excluded:", length(excluded_pairs), "\n")
  cat("Retained pairs:\n")
  print(paired_ids)
  cat("Excluded pairs:\n")
  print(excluded_pairs)
  print(table(pb_paired$progression_use))
  
  return(list(
    pb_raw = pb_raw,
    pb_filtered = pb_filtered,
    pb_paired = pb_paired,
    paired_ids = paired_ids,
    excluded_pairs = excluded_pairs,
    high_cutoff = high_cutoff,
    min_cells = min_cells,
    group_name = group_name
  ))
}




# ============================================================
# 4. Paired test helper
# ============================================================

paired_test_summary_v3 <- function(
    pb_df,
    value_col,
    group_name,
    min_cells
) {
  
  wide_df <- pb_df %>%
    dplyr::select(
      pair_id,
      progression_use,
      n_cells,
      value = dplyr::all_of(value_col)
    ) %>%
    tidyr::pivot_wider(
      names_from = progression_use,
      values_from = c(value, n_cells)
    ) %>%
    dplyr::filter(
      !is.na(value_Primary),
      !is.na(value_Recurrent)
    ) %>%
    dplyr::mutate(
      delta_Recurrent_minus_Primary = value_Recurrent - value_Primary,
      min_cells_pair = pmin(n_cells_Primary, n_cells_Recurrent),
      max_cells_pair = pmax(n_cells_Primary, n_cells_Recurrent),
      cell_ratio = max_cells_pair / min_cells_pair
    )
  
  if (nrow(wide_df) < 3) {
    return(data.frame(
      cell_group = group_name,
      min_cells = min_cells,
      metric = value_col,
      n_pairs = nrow(wide_df),
      mean_primary = NA,
      mean_recurrent = NA,
      mean_delta = NA,
      median_primary = NA,
      median_recurrent = NA,
      median_delta = NA,
      n_up = NA,
      n_down = NA,
      paired_wilcox_two_sided_p = NA,
      paired_wilcox_greater_p = NA,
      paired_t_two_sided_p = NA,
      paired_t_greater_p = NA,
      retained_pairs = paste(wide_df$pair_id, collapse = ";"),
      down_pairs = NA,
      up_pairs = NA
    ))
  }
  
  wt_two <- suppressWarnings(
    wilcox.test(
      wide_df$value_Recurrent,
      wide_df$value_Primary,
      paired = TRUE,
      exact = FALSE,
      alternative = "two.sided"
    )
  )
  
  wt_greater <- suppressWarnings(
    wilcox.test(
      wide_df$value_Recurrent,
      wide_df$value_Primary,
      paired = TRUE,
      exact = FALSE,
      alternative = "greater"
    )
  )
  
  tt_two <- t.test(
    wide_df$value_Recurrent,
    wide_df$value_Primary,
    paired = TRUE,
    alternative = "two.sided"
  )
  
  tt_greater <- t.test(
    wide_df$value_Recurrent,
    wide_df$value_Primary,
    paired = TRUE,
    alternative = "greater"
  )
  
  up_pairs <- wide_df %>%
    dplyr::filter(delta_Recurrent_minus_Primary > 0) %>%
    dplyr::pull(pair_id)
  
  down_pairs <- wide_df %>%
    dplyr::filter(delta_Recurrent_minus_Primary < 0) %>%
    dplyr::pull(pair_id)
  
  out <- data.frame(
    cell_group = group_name,
    min_cells = min_cells,
    metric = value_col,
    n_pairs = nrow(wide_df),
    mean_primary = mean(wide_df$value_Primary, na.rm = TRUE),
    mean_recurrent = mean(wide_df$value_Recurrent, na.rm = TRUE),
    mean_delta = mean(wide_df$delta_Recurrent_minus_Primary, na.rm = TRUE),
    median_primary = median(wide_df$value_Primary, na.rm = TRUE),
    median_recurrent = median(wide_df$value_Recurrent, na.rm = TRUE),
    median_delta = median(wide_df$delta_Recurrent_minus_Primary, na.rm = TRUE),
    n_up = length(up_pairs),
    n_down = length(down_pairs),
    paired_wilcox_two_sided_p = wt_two$p.value,
    paired_wilcox_greater_p = wt_greater$p.value,
    paired_t_two_sided_p = tt_two$p.value,
    paired_t_greater_p = tt_greater$p.value,
    retained_pairs = paste(wide_df$pair_id, collapse = ";"),
    down_pairs = paste(down_pairs, collapse = ";"),
    up_pairs = paste(up_pairs, collapse = ";")
  )
  
  return(out)
}

score_col <- "SenMayo_AUCell"
# ============================================================
# 5. Run sensitivity analysis for min_cells = 1 / 5 / 10
# ============================================================

min_cells_vec <- c(1, 5, 10)

# 以 all myeloid 里出现过的 pair 作为 27 对起点
all_expected_pairs <- sort(unique(as.character(myeloid@meta.data[[pair_col]])))

cat("\n===== Expected pair list from myeloid object =====\n")
print(all_expected_pairs)
cat("Expected pair number:", length(all_expected_pairs), "\n")

all_results <- list()
all_pb_tables <- list()

k <- 1

for (mc in min_cells_vec) {
  
  # -----------------------------
  # All myeloid
  # -----------------------------
  pb_myeloid_res_mc <- make_senescence_pseudobulk_v3(
    obj = myeloid,
    pair_col = pair_col,
    prog_col = prog_col,
    score_col = score_col,
    group_name = "All myeloid",
    min_cells = mc,
    high_cutoff = myeloid_cutoff,
    all_expected_pairs = all_expected_pairs
  )
  
  pb_myeloid_mc <- pb_myeloid_res_mc$pb_paired
  
  all_pb_tables[[paste0("All_myeloid_min", mc)]] <- pb_myeloid_mc
  
  for (metric_i in c("mean_score", "median_score", "senescence_high_fraction")) {
    
    all_results[[k]] <- paired_test_summary_v3(
      pb_df = pb_myeloid_mc,
      value_col = metric_i,
      group_name = "All myeloid",
      min_cells = mc
    )
    
    k <- k + 1
  }
  
  # -----------------------------
  # Macrophage/TAM-like
  # -----------------------------
  pb_mac_res_mc <- make_senescence_pseudobulk_v3(
    obj = mac,
    pair_col = pair_col,
    prog_col = prog_col,
    score_col = score_col,
    group_name = "Macrophage/TAM-like",
    min_cells = mc,
    high_cutoff = mac_cutoff,
    all_expected_pairs = all_expected_pairs
  )
  
  pb_mac_mc <- pb_mac_res_mc$pb_paired
  
  all_pb_tables[[paste0("Macrophage_TAM_like_min", mc)]] <- pb_mac_mc
  
  for (metric_i in c("mean_score", "median_score", "senescence_high_fraction")) {
    
    all_results[[k]] <- paired_test_summary_v3(
      pb_df = pb_mac_mc,
      value_col = metric_i,
      group_name = "Macrophage/TAM-like",
      min_cells = mc
    )
    
    k <- k + 1
  }
}





# ============================================================
# 6. Summary table
# ============================================================

pseudobulk_min_cells_summary <- dplyr::bind_rows(all_results) %>%
  dplyr::mutate(
    paired_wilcox_two_sided_p_BH = p.adjust(paired_wilcox_two_sided_p, method = "BH"),
    paired_wilcox_greater_p_BH = p.adjust(paired_wilcox_greater_p, method = "BH"),
    paired_t_two_sided_p_BH = p.adjust(paired_t_two_sided_p, method = "BH"),
    paired_t_greater_p_BH = p.adjust(paired_t_greater_p, method = "BH")
  ) %>%
  dplyr::arrange(
    cell_group,
    metric,
    min_cells
  )

cat("\n===== Pseudobulk min_cells sensitivity summary =====\n")
print(as_tibble(pseudobulk_min_cells_summary), n = Inf)

write.csv(
  pseudobulk_min_cells_summary,
  "/home/sjq/GSE174554 30v30/results/tables/Pseudobulk_SenMayo_min_cells_1_5_10_pvalue_summary.csv",
  row.names = FALSE
)















# ============================================================
# Final paired pseudobulk plot
# Metric: SenMayo-high fraction
# QC: min_cells = 10
# Groups: All myeloid and Macrophage/TAM-like
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
})

# ============================================================
# 0. Basic settings
# ============================================================

myeloid <- myeloid15
DefaultAssay(myeloid) <- "RNA"

pair_col <- "pair"
prog_col <- "progression"
score_col <- "SenMayo_AUCell"
min_cells_main <- 10

mac <- subset(
  myeloid,
  subset = myeloid_major_anno_new == "Macrophage/TAM-like"
)

DefaultAssay(mac) <- "RNA"

myeloid_cutoff <- quantile(myeloid$SenMayo_AUCell, 0.80, na.rm = TRUE)
mac_cutoff <- quantile(mac$SenMayo_AUCell, 0.80, na.rm = TRUE)

all_expected_pairs <- sort(unique(as.character(myeloid@meta.data[[pair_col]])))

cat("\n===== Cutoffs =====\n")
cat("All myeloid cutoff:", myeloid_cutoff, "\n")
cat("Macrophage/TAM-like cutoff:", mac_cutoff, "\n")
cat("Expected pair number:", length(all_expected_pairs), "\n")






# ============================================================
# 1. Pseudobulk helper function
# ============================================================

make_senescence_pseudobulk_final <- function(
    obj,
    pair_col = "pair",
    prog_col = "progression",
    score_col = "SenMayo_AUCell",
    group_name = "Myeloid",
    min_cells = 10,
    high_cutoff = NULL,
    all_expected_pairs = NULL
) {
  
  meta <- obj@meta.data %>%
    as.data.frame() %>%
    tibble::rownames_to_column("cell")
  
  if (is.null(high_cutoff)) {
    high_cutoff <- quantile(meta[[score_col]], 0.80, na.rm = TRUE)
  }
  
  meta2 <- meta %>%
    dplyr::mutate(
      pair_id = as.character(.data[[pair_col]]),
      progression_use = as.character(.data[[prog_col]]),
      progression_use = dplyr::case_when(
        progression_use %in% c("Primary", "primary", "P", "Pri") ~ "Primary",
        progression_use %in% c("Recurrent", "recurrent", "R", "Rec") ~ "Recurrent",
        TRUE ~ progression_use
      ),
      score = as.numeric(.data[[score_col]]),
      SenMayo_high_local = score >= high_cutoff
    ) %>%
    dplyr::filter(
      progression_use %in% c("Primary", "Recurrent"),
      !is.na(pair_id),
      !is.na(score),
      is.finite(score)
    )
  
  pb_raw <- meta2 %>%
    dplyr::group_by(pair_id, progression_use) %>%
    dplyr::summarise(
      n_cells = dplyr::n(),
      mean_score = mean(score, na.rm = TRUE),
      median_score = median(score, na.rm = TRUE),
      n_SenMayo_high = sum(SenMayo_high_local, na.rm = TRUE),
      senescence_high_fraction = n_SenMayo_high / n_cells * 100,
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      cell_group = group_name
    )
  
  pb_filtered <- pb_raw %>%
    dplyr::filter(n_cells >= min_cells)
  
  paired_ids <- pb_filtered %>%
    dplyr::distinct(pair_id, progression_use) %>%
    dplyr::group_by(pair_id) %>%
    dplyr::summarise(
      n_progression = dplyr::n_distinct(progression_use),
      .groups = "drop"
    ) %>%
    dplyr::filter(n_progression == 2) %>%
    dplyr::pull(pair_id)
  
  pb_paired <- pb_filtered %>%
    dplyr::filter(pair_id %in% paired_ids) %>%
    dplyr::mutate(
      progression_use = factor(progression_use, levels = c("Primary", "Recurrent"))
    ) %>%
    dplyr::arrange(pair_id, progression_use)
  
  if (is.null(all_expected_pairs)) {
    all_expected_pairs <- sort(unique(pb_raw$pair_id))
  }
  
  excluded_pairs <- setdiff(all_expected_pairs, paired_ids)
  
  cat("\n==============================\n")
  cat("Pseudobulk group:", group_name, "\n")
  cat("min_cells:", min_cells, "\n")
  cat("==============================\n")
  cat("High cutoff =", high_cutoff, "\n")
  cat("Paired pairs retained:", length(paired_ids), "\n")
  cat("Pairs excluded:", length(excluded_pairs), "\n")
  cat("Retained pairs:\n")
  print(paired_ids)
  cat("Excluded pairs:\n")
  print(excluded_pairs)
  
  return(list(
    pb_raw = pb_raw,
    pb_paired = pb_paired,
    paired_ids = paired_ids,
    excluded_pairs = excluded_pairs,
    high_cutoff = high_cutoff
  ))
}








# ============================================================
# 2. Run pseudobulk with min_cells = 10
# ============================================================

pb_myeloid_final_res <- make_senescence_pseudobulk_final(
  obj = myeloid,
  pair_col = pair_col,
  prog_col = prog_col,
  score_col = score_col,
  group_name = "All myeloid",
  min_cells = min_cells_main,
  high_cutoff = myeloid_cutoff,
  all_expected_pairs = all_expected_pairs
)

pb_mac_final_res <- make_senescence_pseudobulk_final(
  obj = mac,
  pair_col = pair_col,
  prog_col = prog_col,
  score_col = score_col,
  group_name = "Macrophage/TAM-like",
  min_cells = min_cells_main,
  high_cutoff = mac_cutoff,
  all_expected_pairs = all_expected_pairs
)

pb_myeloid_final <- pb_myeloid_final_res$pb_paired
pb_mac_final <- pb_mac_final_res$pb_paired

cat("\n===== Final all myeloid pseudobulk table =====\n")
print(as_tibble(pb_myeloid_final), n = Inf)

cat("\n===== Final macrophage pseudobulk table =====\n")
print(as_tibble(pb_mac_final), n = Inf)






# ============================================================
# 3. Plot helper
# ============================================================

format_p <- function(p) {
  if (is.na(p)) {
    return("NA")
  } else if (p < 0.001) {
    return("<0.001")
  } else {
    return(signif(p, 3))
  }
}

make_paired_plot_data <- function(pb_df, value_col) {
  
  wide_df <- pb_df %>%
    dplyr::select(
      pair_id,
      progression_use,
      n_cells,
      value = dplyr::all_of(value_col)
    ) %>%
    tidyr::pivot_wider(
      names_from = progression_use,
      values_from = c(value, n_cells)
    ) %>%
    dplyr::filter(
      !is.na(value_Primary),
      !is.na(value_Recurrent)
    ) %>%
    dplyr::mutate(
      delta = value_Recurrent - value_Primary,
      direction = ifelse(delta >= 0, "Up", "Down")
    )
  
  long_df <- wide_df %>%
    dplyr::select(pair_id, value_Primary, value_Recurrent, delta) %>%
    tidyr::pivot_longer(
      cols = c(value_Primary, value_Recurrent),
      names_to = "progression_use",
      values_to = "value"
    ) %>%
    dplyr::mutate(
      progression_use = dplyr::case_when(
        progression_use == "value_Primary" ~ "Primary",
        progression_use == "value_Recurrent" ~ "Recurrent"
      ),
      progression_use = factor(progression_use, levels = c("Primary", "Recurrent"))
    )
  
  return(list(
    wide = wide_df,
    long = long_df
  ))
}

plot_paired_pseudobulk_final <- function(
    pb_df,
    value_col = "senescence_high_fraction",
    title_text = "All myeloid",
    y_label = "SenMayo-high cells (%)"
) {
  
  dat_list <- make_paired_plot_data(pb_df, value_col)
  wide_df <- dat_list$wide
  long_df <- dat_list$long
  
  wt_two <- suppressWarnings(
    wilcox.test(
      wide_df$value_Recurrent,
      wide_df$value_Primary,
      paired = TRUE,
      exact = FALSE,
      alternative = "two.sided"
    )
  )
  
  tt_two <- t.test(
    wide_df$value_Recurrent,
    wide_df$value_Primary,
    paired = TRUE,
    alternative = "two.sided"
  )
  
  n_pair <- nrow(wide_df)
  mean_delta <- mean(wide_df$delta, na.rm = TRUE)
  n_up <- sum(wide_df$delta > 0, na.rm = TRUE)
  n_down <- sum(wide_df$delta < 0, na.rm = TRUE)
  
  label_text <- paste0(
    "n = ", n_pair, " pairs",
    "\nΔmean = ", sprintf("%.2f", mean_delta), " pp",
    "\nUp / down = ", n_up, " / ", n_down,
    "\nWilcoxon p = ", format_p(wt_two$p.value)
  )
  
  y_max <- max(long_df$value, na.rm = TRUE)
  y_min <- min(long_df$value, na.rm = TRUE)
  y_range <- y_max - y_min
  y_anno <- y_max + 0.22 * y_range
  
  if (!is.finite(y_anno) || y_range == 0) {
    y_anno <- y_max * 1.2 + 1
  }
  
  p <- ggplot(
    long_df,
    aes(
      x = progression_use,
      y = value,
      group = pair_id
    )
  ) +
    geom_line(
      color = "grey55",
      linewidth = 0.55,
      alpha = 0.75
    ) +
    geom_point(
      aes(fill = progression_use),
      shape = 21,
      size = 3.3,
      color = "black",
      stroke = 0.35,
      alpha = 0.95
    ) +
    stat_summary(
      aes(group = progression_use),
      fun = mean,
      geom = "crossbar",
      width = 0.50,
      linewidth = 0.50,
      color = "black"
    ) +
    annotate(
      "text",
      x = 1.5,
      y = y_anno,
      label = label_text,
      size = 4.1,
      fontface = "bold",
      lineheight = 0.95
    ) +
    scale_fill_manual(
      values = c(
        "Primary" = "#8FBBD9",
        "Recurrent" = "#D96B5F"
      )
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0.04, 0.28))
    ) +
    labs(
      title = title_text,
      x = NULL,
      y = y_label
    ) +
    theme_classic(base_size = 15) +
    theme(
      legend.position = "none",
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 17,
        margin = margin(b = 8)
      ),
      axis.title.y = element_text(
        face = "bold",
        size = 15
      ),
      axis.text.x = element_text(
        face = "bold",
        color = "black",
        size = 14
      ),
      axis.text.y = element_text(
        color = "black",
        size = 12
      ),
      axis.line = element_line(
        linewidth = 0.9,
        color = "black"
      ),
      axis.ticks = element_line(
        linewidth = 0.8,
        color = "black"
      ),
      plot.margin = margin(t = 12, r = 14, b = 10, l = 12)
    )
  
  return(p)
}







# ============================================================
# 4. Final figure: SenMayo-high fraction
# ============================================================

p_myeloid_high_final <- plot_paired_pseudobulk_final(
  pb_df = pb_myeloid_final,
  value_col = "senescence_high_fraction",
  title_text = "All myeloid cells",
  y_label = "SenMayo-high cells (%)"
)
p_myeloid_high_final
p_mac_high_final <- plot_paired_pseudobulk_final(
  pb_df = pb_mac_final,
  value_col = "senescence_high_fraction",
  title_text = "Macrophage/TAM-like cells",
  y_label = "SenMayo-high cells (%)"
)
p_mac_high_final
p_final_high_fraction <- p_myeloid_high_final + p_mac_high_final +
  patchwork::plot_layout(nrow = 1) +
  patchwork::plot_annotation(
    title = "Paired pseudobulk comparison of SenMayo-high fraction",
    subtitle = paste0(
      "QC criterion: at least ", min_cells_main,
      " cells per pair × progression pseudobulk sample"
    ),
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 20
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 12
      )
    )
  )

print(p_final_high_fraction)










# ============================================================
# 5. Optional figure: Mean SenMayo AUCell score
# ============================================================

plot_paired_pseudobulk_mean <- function(
    pb_df,
    value_col = "mean_score",
    title_text = "All myeloid",
    y_label = "Mean SenMayo AUCell score"
) {
  
  dat_list <- make_paired_plot_data(pb_df, value_col)
  wide_df <- dat_list$wide
  long_df <- dat_list$long
  
  wt_two <- suppressWarnings(
    wilcox.test(
      wide_df$value_Recurrent,
      wide_df$value_Primary,
      paired = TRUE,
      exact = FALSE,
      alternative = "two.sided"
    )
  )
  
  n_pair <- nrow(wide_df)
  mean_delta <- mean(wide_df$delta, na.rm = TRUE)
  n_up <- sum(wide_df$delta > 0, na.rm = TRUE)
  n_down <- sum(wide_df$delta < 0, na.rm = TRUE)
  
  label_text <- paste0(
    "n = ", n_pair, " pairs",
    "\nΔmean = ", signif(mean_delta, 3),
    "\nUp / down = ", n_up, " / ", n_down,
    "\nWilcoxon p = ", format_p(wt_two$p.value)
  )
  
  y_max <- max(long_df$value, na.rm = TRUE)
  y_min <- min(long_df$value, na.rm = TRUE)
  y_range <- y_max - y_min
  y_anno <- y_max + 0.22 * y_range
  
  p <- ggplot(
    long_df,
    aes(
      x = progression_use,
      y = value,
      group = pair_id
    )
  ) +
    geom_line(
      color = "grey55",
      linewidth = 0.55,
      alpha = 0.75
    ) +
    geom_point(
      aes(fill = progression_use),
      shape = 21,
      size = 3.3,
      color = "black",
      stroke = 0.35,
      alpha = 0.95
    ) +
    stat_summary(
      aes(group = progression_use),
      fun = mean,
      geom = "crossbar",
      width = 0.50,
      linewidth = 0.50,
      color = "black"
    ) +
    annotate(
      "text",
      x = 1.5,
      y = y_anno,
      label = label_text,
      size = 4.1,
      fontface = "bold",
      lineheight = 0.95
    ) +
    scale_fill_manual(
      values = c(
        "Primary" = "#8FBBD9",
        "Recurrent" = "#D96B5F"
      )
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0.04, 0.28))
    ) +
    labs(
      title = title_text,
      x = NULL,
      y = y_label
    ) +
    theme_classic(base_size = 15) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 17),
      axis.title.y = element_text(face = "bold", size = 15),
      axis.text.x = element_text(face = "bold", color = "black", size = 14),
      axis.text.y = element_text(color = "black", size = 12),
      axis.line = element_line(linewidth = 0.9, color = "black"),
      axis.ticks = element_line(linewidth = 0.8, color = "black"),
      plot.margin = margin(t = 12, r = 14, b = 10, l = 12)
    )
  
  return(p)
}

p_myeloid_mean_final <- plot_paired_pseudobulk_mean(
  pb_df = pb_myeloid_final,
  value_col = "mean_score",
  title_text = "All myeloid cells",
  y_label = "Mean SenMayo AUCell score"
)

p_mac_mean_final <- plot_paired_pseudobulk_mean(
  pb_df = pb_mac_final,
  value_col = "mean_score",
  title_text = "Macrophage/TAM-like cells",
  y_label = "Mean SenMayo AUCell score"
)

p_final_mean_score <- p_myeloid_mean_final + p_mac_mean_final +
  patchwork::plot_layout(nrow = 1) +
  patchwork::plot_annotation(
    title = "Paired pseudobulk comparison of mean SenMayo activity",
    subtitle = paste0(
      "QC criterion: at least ", min_cells_main,
      " cells per pair × progression pseudobulk sample"
    ),
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 20),
      plot.subtitle = element_text(hjust = 0.5, size = 12)
    )
  )

print(p_final_mean_score)











#美化一下
format_p <- function(p) {
  if (is.na(p)) {
    return("NA")
  } else if (p < 0.001) {
    return("<0.001")
  } else {
    return(formatC(p, format = "f", digits = 3))
  }
}
make_paired_plot_data <- function(pb_df, value_col) {
  
  wide_df <- pb_df %>%
    dplyr::select(
      pair_id,
      progression_use,
      n_cells,
      value = dplyr::all_of(value_col)
    ) %>%
    tidyr::pivot_wider(
      names_from = progression_use,
      values_from = c(value, n_cells)
    ) %>%
    dplyr::filter(
      !is.na(value_Primary),
      !is.na(value_Recurrent)
    ) %>%
    dplyr::mutate(
      delta = value_Recurrent - value_Primary
    )
  
  long_df <- wide_df %>%
    dplyr::select(pair_id, value_Primary, value_Recurrent, delta) %>%
    tidyr::pivot_longer(
      cols = c(value_Primary, value_Recurrent),
      names_to = "progression_use",
      values_to = "value"
    ) %>%
    dplyr::mutate(
      progression_use = dplyr::case_when(
        progression_use == "value_Primary" ~ "Primary",
        progression_use == "value_Recurrent" ~ "Recurrent"
      ),
      progression_use = factor(progression_use, levels = c("Primary", "Recurrent"))
    )
  
  return(list(
    wide = wide_df,
    long = long_df
  ))
}

plot_paired_pseudobulk_final2 <- function(
    pb_df,
    value_col = "senescence_high_fraction",
    title_text = "All myeloid cells",
    y_label = "SenMayo-high cells (%)"
) {
  
  dat_list <- make_paired_plot_data(pb_df, value_col)
  wide_df <- dat_list$wide
  long_df <- dat_list$long
  
  wt_two <- suppressWarnings(
    wilcox.test(
      wide_df$value_Recurrent,
      wide_df$value_Primary,
      paired = TRUE,
      exact = FALSE,
      alternative = "two.sided"
    )
  )
  
  mean_delta <- mean(wide_df$delta, na.rm = TRUE)
  
  label_text <- paste0(
    "\u0394mean = ", sprintf("%.2f", mean_delta), " pp",
    "\nWilcoxon p = ", format_p(wt_two$p.value)
  )
  
  y_max <- max(long_df$value, na.rm = TRUE)
  y_min <- min(long_df$value, na.rm = TRUE)
  y_range <- y_max - y_min
  y_anno <- y_max + 0.20 * y_range
  
  if (!is.finite(y_anno) || y_range == 0) {
    y_anno <- y_max * 1.15 + 1
  }
  
  p <- ggplot(
    long_df,
    aes(
      x = progression_use,
      y = value,
      group = pair_id
    )
  ) +
    geom_line(
      color = "grey65",
      linewidth = 0.6,
      alpha = 0.75
    ) +
    geom_point(
      aes(fill = progression_use),
      shape = 21,
      size = 3.6,
      color = "black",
      stroke = 0.35,
      alpha = 0.95
    ) +
    stat_summary(
      aes(group = progression_use),
      fun = mean,
      geom = "crossbar",
      width = 0.52,
      linewidth = 0.7,
      color = "black"
    ) +
    annotate(
      "text",
      x = 1.5,
      y = y_anno,
      label = label_text,
      size = 4.3,
      fontface = "bold",
      lineheight = 1.0
    ) +
    scale_fill_manual(
      values = c(
        "Primary" = "#9BC3E1",
        "Recurrent" = "#DE7B6B"
      )
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0.04, 0.24))
    ) +
    labs(
      title = title_text,
      x = NULL,
      y = y_label
    ) +
    theme_classic(base_size = 15) +
    theme(
      legend.position = "none",
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 16,
        margin = margin(b = 8)
      ),
      axis.title.y = element_text(
        face = "bold",
        size = 15
      ),
      axis.text.x = element_text(
        face = "bold",
        color = "black",
        size = 14
      ),
      axis.text.y = element_text(
        color = "black",
        size = 12
      ),
      axis.line = element_line(
        linewidth = 0.9,
        color = "black"
      ),
      axis.ticks = element_line(
        linewidth = 0.8,
        color = "black"
      ),
      plot.margin = margin(t = 10, r = 12, b = 10, l = 10)
    )
  
  return(p)
}
plot_paired_pseudobulk_mean2 <- function(
    pb_df,
    value_col = "mean_score",
    title_text = "All myeloid cells",
    y_label = "Mean SenMayo AUCell score"
) {
  
  dat_list <- make_paired_plot_data(pb_df, value_col)
  wide_df <- dat_list$wide
  long_df <- dat_list$long
  
  wt_two <- suppressWarnings(
    wilcox.test(
      wide_df$value_Recurrent,
      wide_df$value_Primary,
      paired = TRUE,
      exact = FALSE,
      alternative = "two.sided"
    )
  )
  
  mean_delta <- mean(wide_df$delta, na.rm = TRUE)
  
  label_text <- paste0(
    "\u0394mean = ", sprintf("%.5f", mean_delta),
    "\nWilcoxon p = ", format_p(wt_two$p.value)
  )
  
  y_max <- max(long_df$value, na.rm = TRUE)
  y_min <- min(long_df$value, na.rm = TRUE)
  y_range <- y_max - y_min
  y_anno <- y_max + 0.18 * y_range
  
  p <- ggplot(
    long_df,
    aes(
      x = progression_use,
      y = value,
      group = pair_id
    )
  ) +
    geom_line(
      color = "grey65",
      linewidth = 0.6,
      alpha = 0.75
    ) +
    geom_point(
      aes(fill = progression_use),
      shape = 21,
      size = 3.6,
      color = "black",
      stroke = 0.35,
      alpha = 0.95
    ) +
    stat_summary(
      aes(group = progression_use),
      fun = mean,
      geom = "crossbar",
      width = 0.52,
      linewidth = 0.7,
      color = "black"
    ) +
    annotate(
      "text",
      x = 1.5,
      y = y_anno,
      label = label_text,
      size = 4.3,
      fontface = "bold",
      lineheight = 1.0
    ) +
    scale_fill_manual(
      values = c(
        "Primary" = "#9BC3E1",
        "Recurrent" = "#DE7B6B"
      )
    ) +
    scale_y_continuous(
      expand = expansion(mult = c(0.04, 0.24))
    ) +
    labs(
      title = title_text,
      x = NULL,
      y = y_label
    ) +
    theme_classic(base_size = 15) +
    theme(
      legend.position = "none",
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 16,
        margin = margin(b = 8)
      ),
      axis.title.y = element_text(
        face = "bold",
        size = 15
      ),
      axis.text.x = element_text(
        face = "bold",
        color = "black",
        size = 14
      ),
      axis.text.y = element_text(
        color = "black",
        size = 12
      ),
      axis.line = element_line(
        linewidth = 0.9,
        color = "black"
      ),
      axis.ticks = element_line(
        linewidth = 0.8,
        color = "black"
      ),
      plot.margin = margin(t = 10, r = 12, b = 10, l = 10)
    )
  
  return(p)
}





p_myeloid_high_final2 <- plot_paired_pseudobulk_final2(
  pb_df = pb_myeloid_final,
  value_col = "senescence_high_fraction",
  title_text = "All myeloid cells",
  y_label = "SenMayo-high cells (%)"
)

p_mac_high_final2 <- plot_paired_pseudobulk_final2(
  pb_df = pb_mac_final,
  value_col = "senescence_high_fraction",
  title_text = "Macrophage/TAM-like cells",
  y_label = "SenMayo-high cells (%)"
)

p_final_high_fraction2 <- p_myeloid_high_final2 + p_mac_high_final2 +
  patchwork::plot_layout(nrow = 1) +
  patchwork::plot_annotation(
    title = "Paired pseudobulk comparison of SenMayo-high fraction",
    subtitle = "QC criterion: at least 10 cells per pair × progression pseudobulk sample",
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 21
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 11
      )
    )
  )

print(p_final_high_fraction2)







p_myeloid_mean_final2 <- plot_paired_pseudobulk_mean2(
  pb_df = pb_myeloid_final,
  value_col = "mean_score",
  title_text = "All myeloid cells",
  y_label = "Mean SenMayo AUCell score"
)

p_mac_mean_final2 <- plot_paired_pseudobulk_mean2(
  pb_df = pb_mac_final,
  value_col = "mean_score",
  title_text = "Macrophage/TAM-like cells",
  y_label = "Mean SenMayo AUCell score"
)

p_final_mean_score2 <- p_myeloid_mean_final2 + p_mac_mean_final2 +
  patchwork::plot_layout(nrow = 1) +
  patchwork::plot_annotation(
    title = "Paired pseudobulk comparison of mean SenMayo activity",
    subtitle = "QC criterion: at least 10 cells per pair × progression pseudobulk sample",
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 21
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 11
      )
    )
  )

print(p_final_mean_score2)
