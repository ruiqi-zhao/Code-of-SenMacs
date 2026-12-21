library(Biobase)

library(BisqueRNA)
library(data.table)

bulk_expr <- fread("/home/sjq/GSE174554 30v30/results/TCGA/GBM_fpkm_mRNA_01A.txt", data.table = FALSE)
rownames(bulk_expr) <- bulk_expr[, 1]
bulk_expr <- bulk_expr[, -1]
bulk_expr <- as.matrix(bulk_expr)
bulk_eset <- ExpressionSet(assayData = bulk_expr)


surv <- fread("/home/sjq/GSE174554 30v30/results/TCGA/TCGA-GBM.survival.tsv", data.table = FALSE)
surv<-surv[,-3]
head(surv)


rownames(surv) <- surv$sample
surv<-surv[,-1]
# Step 2: 把 rownames 的 "-" 替换为 "."，统一为 senescent_freq 的格式
rownames(surv) <- gsub("-", ".", rownames(surv))








# ============================================================
# Intrinsic SenMayo-high TAM deconvolution and survival analysis
# Author: full reproducible script
# Output directory:
# /home/sjq/GSE174554 30v30/results/TCGA
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Biobase)
  library(BisqueRNA)
  library(dplyr)
  library(tibble)
  library(survival)
  library(ggplot2)
  library(Matrix)
})

options(stringsAsFactors = FALSE)
options(width = 200)

result_dir <- "/home/sjq/GSE174554 30v30/results/TCGA"
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 0. Check required objects
# ============================================================

required_objects <- c("gse", "myeloid15", "bulk_expr", "surv")
missing_objects <- required_objects[!sapply(required_objects, exists)]

if (length(missing_objects) > 0) {
  stop("Missing required objects: ", paste(missing_objects, collapse = ", "))
}

DefaultAssay(gse) <- "RNA"
DefaultAssay(myeloid15) <- "RNA"

if (!"myeloid_major_anno_new" %in% colnames(myeloid15@meta.data)) {
  stop("myeloid15$myeloid_major_anno_new not found. Please make sure myeloid15 has final myeloid annotation.")
}

if (!"SenMayo_AUCell" %in% colnames(gse@meta.data)) {
  stop("gse$SenMayo_AUCell not found.")
}

if (!"celltype_final" %in% colnames(gse@meta.data)) {
  stop("gse$celltype_final not found.")
}

# ============================================================
# 1. Define macrophage-intrinsic SenMayo-high TAM
#    Macrophage/TAM-like 内部 SenMayo_AUCell top20%
# ============================================================

meta <- gse@meta.data

if ("Mac_intrinsic_SenMayo_high" %in% colnames(meta)) {
  meta$Mac_intrinsic_SenMayo_high <- NULL
}

meta$myeloid_major_anno_intrinsic <- NA_character_

common_cells <- intersect(rownames(meta), colnames(myeloid15))

meta[common_cells, "myeloid_major_anno_intrinsic"] <- as.character(
  myeloid15$myeloid_major_anno_new[
    match(common_cells, colnames(myeloid15))
  ]
)

mac_idx <- !is.na(meta$myeloid_major_anno_intrinsic) &
  meta$myeloid_major_anno_intrinsic == "Macrophage/TAM-like"

mac_senmayo_cutoff <- quantile(
  meta$SenMayo_AUCell[mac_idx],
  probs = 0.80,
  na.rm = TRUE
)

meta$Mac_intrinsic_SenMayo_high <- FALSE

meta$Mac_intrinsic_SenMayo_high[mac_idx] <-
  meta$SenMayo_AUCell[mac_idx] >= mac_senmayo_cutoff

cat("\n===== Macrophage/TAM-like intrinsic SenMayo cutoff =====\n")
cat("Cutoff:", mac_senmayo_cutoff, "\n")
cat("Macrophage/TAM-like cells:", sum(mac_idx), "\n")
cat("Intrinsic SenMayo-high TAM cells:", sum(meta$Mac_intrinsic_SenMayo_high[mac_idx]), "\n")
cat(
  "Intrinsic SenMayo-high TAM percent:",
  round(sum(meta$Mac_intrinsic_SenMayo_high[mac_idx]) / sum(mac_idx) * 100, 2),
  "%\n"
)

# ============================================================
# 2. Build deconvolution labels
# ============================================================

meta$deconv_celltype_intrinsic <- as.character(meta$celltype_final)
meta$deconv_celltype_intrinsic <- gsub("[ /\\-]+", "_", meta$deconv_celltype_intrinsic)

micro_idx <- !is.na(meta$myeloid_major_anno_intrinsic) &
  meta$myeloid_major_anno_intrinsic == "Microglia-like"

mono_idx <- !is.na(meta$myeloid_major_anno_intrinsic) &
  meta$myeloid_major_anno_intrinsic == "Monocyte-like"

tam_high_idx <- mac_idx & meta$Mac_intrinsic_SenMayo_high
tam_low_idx  <- mac_idx & !meta$Mac_intrinsic_SenMayo_high

meta$deconv_celltype_intrinsic[micro_idx] <- "Microglia_like"
meta$deconv_celltype_intrinsic[mono_idx]  <- "Monocyte_like"

meta$deconv_celltype_intrinsic[tam_high_idx] <-
  "Intrinsic_SenMayo_high_Macrophage_TAM_like"

meta$deconv_celltype_intrinsic[tam_low_idx] <-
  "Intrinsic_SenMayo_low_Macrophage_TAM_like"

gse@meta.data <- meta

deconv_state_table <- as.data.frame(table(gse$deconv_celltype_intrinsic, useNA = "ifany"))
colnames(deconv_state_table) <- c("cell_state", "n_cells")

cat("\n===== Deconvolution cell states =====\n")
print(deconv_state_table)

write.csv(
  deconv_state_table,
  file = file.path(result_dir, "intrinsic_TAM_deconv_cell_state_counts.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    definition = "Macrophage/TAM-like intrinsic top20 SenMayo_AUCell",
    cutoff = as.numeric(mac_senmayo_cutoff),
    n_macrophage_TAM_like = sum(mac_idx),
    n_intrinsic_SenMayo_high_TAM = sum(meta$Mac_intrinsic_SenMayo_high[mac_idx]),
    percent_intrinsic_SenMayo_high_TAM = sum(meta$Mac_intrinsic_SenMayo_high[mac_idx]) / sum(mac_idx) * 100
  ),
  file = file.path(result_dir, "intrinsic_TAM_SenMayo_top20_definition_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 3. Build ExpressionSet for BisqueRNA
# ============================================================

bulk_expr2 <- bulk_expr
bulk_expr2 <- bulk_expr2[!duplicated(rownames(bulk_expr2)), , drop = FALSE]
storage.mode(bulk_expr2) <- "numeric"

sc_meta <- gse@meta.data %>%
  rownames_to_column("cell") %>%
  filter(!is.na(deconv_celltype_intrinsic))

if ("orig.ident" %in% colnames(sc_meta)) {
  sc_meta$SubjectName <- as.character(sc_meta$orig.ident)
} else if ("sample" %in% colnames(sc_meta)) {
  sc_meta$SubjectName <- as.character(sc_meta$sample)
} else {
  sc_meta$SubjectName <- "sc_subject_1"
}

cat("\n===== Single-cell subject information =====\n")
print(as.data.frame(table(sc_meta$SubjectName)))

sc_expr <- GetAssayData(gse, assay = "RNA", slot = "data")

shared_genes <- intersect(rownames(sc_expr), rownames(bulk_expr2))

cat("\n===== Shared genes and matrix size =====\n")
cat("Shared genes:", length(shared_genes), "\n")
cat("Single cells:", nrow(sc_meta), "\n")
cat("Bulk samples:", ncol(bulk_expr2), "\n")
cat(
  "Estimated dense sc matrix memory:",
  round(length(shared_genes) * nrow(sc_meta) * 8 / 1024^3, 2),
  "GB\n"
)

if (length(shared_genes) < 3000) {
  warning("Shared genes fewer than 3000. Please check gene symbols.")
}

genes_use <- shared_genes
cells_use <- sc_meta$cell

sc_mat_use <- as.matrix(sc_expr[genes_use, cells_use, drop = FALSE])
bulk_mat_use <- as.matrix(bulk_expr2[genes_use, , drop = FALSE])

sc_meta_use <- sc_meta %>%
  arrange(match(cell, cells_use))

sc_pheno <- data.frame(
  cellType = sc_meta_use$deconv_celltype_intrinsic,
  SubjectName = sc_meta_use$SubjectName,
  row.names = sc_meta_use$cell
)

sc_eset_intrinsic <- ExpressionSet(
  assayData = sc_mat_use,
  phenoData = AnnotatedDataFrame(sc_pheno)
)

bulk_eset_intrinsic <- ExpressionSet(
  assayData = bulk_mat_use
)

cat("\n===== ExpressionSet dimensions =====\n")
cat("sc_eset:", nrow(exprs(sc_eset_intrinsic)), "genes x", ncol(exprs(sc_eset_intrinsic)), "cells\n")
cat("bulk_eset:", nrow(exprs(bulk_eset_intrinsic)), "genes x", ncol(exprs(bulk_eset_intrinsic)), "samples\n")

# ============================================================
# 4. BisqueRNA deconvolution
# ============================================================

deconv_res_intrinsic <- ReferenceBasedDecomposition(
  bulk.eset = bulk_eset_intrinsic,
  sc.eset = sc_eset_intrinsic,
  markers = NULL,
  use.overlap = FALSE
)

saveRDS(
  deconv_res_intrinsic,
  file = file.path(result_dir, "TCGA_GBM_BisqueRNA_intrinsic_TAM_top20_deconv_result.rds")
)

props_intrinsic <- deconv_res_intrinsic$bulk.props

target_cols <- c(
  "Intrinsic_SenMayo_high_Macrophage_TAM_like",
  "Intrinsic_SenMayo_low_Macrophage_TAM_like"
)

if (any(target_cols %in% rownames(props_intrinsic)) &&
    !any(target_cols %in% colnames(props_intrinsic))) {
  props_intrinsic_df <- as.data.frame(t(props_intrinsic))
} else {
  props_intrinsic_df <- as.data.frame(props_intrinsic)
}

props_intrinsic_df <- props_intrinsic_df %>%
  rownames_to_column("sample")

cat("\n===== BisqueRNA deconvolution result columns =====\n")
print(colnames(props_intrinsic_df))

if (!all(target_cols %in% colnames(props_intrinsic_df))) {
  stop("Intrinsic SenMayo-high/low TAM columns not found in deconvolution results.")
}

sen_col <- "Intrinsic_SenMayo_high_Macrophage_TAM_like"
low_col <- "Intrinsic_SenMayo_low_Macrophage_TAM_like"

props_intrinsic_df <- props_intrinsic_df %>%
  mutate(
    intrinsic_sen_tam_abs = .data[[sen_col]],
    intrinsic_low_tam_abs = .data[[low_col]],
    intrinsic_total_tam = intrinsic_sen_tam_abs + intrinsic_low_tam_abs,
    intrinsic_sen_tam_ratio = ifelse(
      intrinsic_total_tam > 0,
      intrinsic_sen_tam_abs / intrinsic_total_tam,
      NA_real_
    )
  )

write.csv(
  props_intrinsic_df,
  file = file.path(result_dir, "TCGA_GBM_BisqueRNA_intrinsic_TAM_top20_deconv_props.csv"),
  row.names = FALSE
)

rm(sc_mat_use, bulk_mat_use, sc_eset_intrinsic, bulk_eset_intrinsic)
gc()


# ============================================================
# 5. Prepare analysis table
#    Main metric:
#    intrinsic_sen_tam_ratio = intrinsic_sen_tam_abs / intrinsic_total_tam
# ============================================================

# 如果当前环境里没有 analysis_intrinsic_df，则尝试从 props_intrinsic_df + surv 重新生成
if (!exists("analysis_intrinsic_df")) {
  
  if (!exists("props_intrinsic_df")) {
    props_file <- file.path(
      result_dir,
      "TCGA_GBM_BisqueRNA_intrinsic_TAM_top20_deconv_props.csv"
    )
    
    if (file.exists(props_file)) {
      props_intrinsic_df <- read.csv(props_file, check.names = FALSE)
      cat("Loaded props_intrinsic_df from:\n", props_file, "\n")
    } else {
      stop("analysis_intrinsic_df 和 props_intrinsic_df 都不存在，也没有找到反卷积比例文件。请先完成 BisqueRNA intrinsic TAM 反卷积。")
    }
  }
  
  # 确保 ratio 相关列存在
  sen_col <- "Intrinsic_SenMayo_high_Macrophage_TAM_like"
  low_col <- "Intrinsic_SenMayo_low_Macrophage_TAM_like"
  
  if (!"intrinsic_sen_tam_abs" %in% colnames(props_intrinsic_df)) {
    if (!sen_col %in% colnames(props_intrinsic_df)) {
      stop("没有 intrinsic_sen_tam_abs，也没有找到 Intrinsic_SenMayo_high_Macrophage_TAM_like 列。")
    }
    props_intrinsic_df$intrinsic_sen_tam_abs <- props_intrinsic_df[[sen_col]]
  }
  
  if (!"intrinsic_low_tam_abs" %in% colnames(props_intrinsic_df)) {
    if (!low_col %in% colnames(props_intrinsic_df)) {
      stop("没有 intrinsic_low_tam_abs，也没有找到 Intrinsic_SenMayo_low_Macrophage_TAM_like 列。")
    }
    props_intrinsic_df$intrinsic_low_tam_abs <- props_intrinsic_df[[low_col]]
  }
  
  if (!"intrinsic_total_tam" %in% colnames(props_intrinsic_df)) {
    props_intrinsic_df$intrinsic_total_tam <- 
      props_intrinsic_df$intrinsic_sen_tam_abs + props_intrinsic_df$intrinsic_low_tam_abs
  }
  
  if (!"intrinsic_sen_tam_ratio" %in% colnames(props_intrinsic_df)) {
    props_intrinsic_df$intrinsic_sen_tam_ratio <- ifelse(
      props_intrinsic_df$intrinsic_total_tam > 0,
      props_intrinsic_df$intrinsic_sen_tam_abs / props_intrinsic_df$intrinsic_total_tam,
      NA_real_
    )
  }
  
  if (!exists("surv")) {
    stop("当前环境中没有 surv 对象，无法合并生存数据。")
  }
  
  surv_df <- as.data.frame(surv)
  
  if (!"sample" %in% colnames(surv_df)) {
    surv_df <- surv_df %>% rownames_to_column("sample")
  }
  
  time_candidates <- c("OS.time", "OS_time", "os.time", "time", "futime", "days_to_death")
  status_candidates <- c("OS", "os", "status", "fustat", "event", "vital_status")
  
  time_col <- time_candidates[time_candidates %in% colnames(surv_df)][1]
  status_col <- status_candidates[status_candidates %in% colnames(surv_df)][1]
  
  if (is.na(time_col) || is.na(status_col)) {
    cat("\nAvailable survival columns:\n")
    print(colnames(surv_df))
    stop("无法自动识别 OS 时间列或生存状态列。")
  }
  
  clean_key <- function(x) {
    x <- gsub("-", ".", x)
    substr(x, 1, 12)
  }
  
  props_intrinsic_df <- props_intrinsic_df %>%
    mutate(sample_key = clean_key(sample))
  
  surv_df <- surv_df %>%
    mutate(
      sample_key = clean_key(sample),
      OS_time = as.numeric(.data[[time_col]]),
      OS_event_raw = .data[[status_col]]
    )
  
  if (is.numeric(surv_df$OS_event_raw) || is.integer(surv_df$OS_event_raw)) {
    surv_df$OS_event <- as.numeric(surv_df$OS_event_raw)
  } else {
    surv_df$OS_event <- ifelse(
      tolower(as.character(surv_df$OS_event_raw)) %in%
        c("1", "dead", "deceased", "death", "yes", "true"),
      1,
      0
    )
  }
  
  analysis_intrinsic_df <- inner_join(
    props_intrinsic_df,
    surv_df %>% select(sample_key, OS_time, OS_event),
    by = "sample_key"
  ) %>%
    filter(
      !is.na(OS_time),
      !is.na(OS_event),
      OS_time > 0
    ) %>%
    distinct(sample_key, .keep_all = TRUE)
}

# 只保留 ratio 可分析样本：total TAM 必须 > 0
ratio_df <- analysis_intrinsic_df %>%
  filter(
    !is.na(intrinsic_sen_tam_ratio),
    !is.na(intrinsic_total_tam),
    intrinsic_total_tam > 0,
    !is.na(OS_time),
    !is.na(OS_event),
    OS_time > 0
  ) %>%
  mutate(
    intrinsic_sen_tam_ratio = as.numeric(intrinsic_sen_tam_ratio),
    intrinsic_total_tam = as.numeric(intrinsic_total_tam)
  )

cat("\n===== Ratio analysis input summary =====\n")
cat("Samples used:", nrow(ratio_df), "\n")
print(summary(ratio_df$intrinsic_sen_tam_ratio))
cat("\nTotal TAM summary:\n")
print(summary(ratio_df$intrinsic_total_tam))

# ============================================================
# 6. Find best cutoff for intrinsic_sen_tam_ratio
#    minprop = 0.25: 每组至少 25% 样本，避免极小分组
# ============================================================

find_best_cutoff_ratio <- function(df, minprop = 0.25) {
  
  metric <- "intrinsic_sen_tam_ratio"
  
  dat <- df %>%
    filter(
      !is.na(.data[[metric]]),
      !is.na(OS_time),
      !is.na(OS_event),
      OS_time > 0
    ) %>%
    mutate(value = as.numeric(.data[[metric]]))
  
  n_total <- nrow(dat)
  min_group_n <- ceiling(n_total * minprop)
  
  candidate_cutoffs <- sort(unique(dat$value))
  candidate_cutoffs <- candidate_cutoffs[
    candidate_cutoffs < max(dat$value, na.rm = TRUE)
  ]
  
  cutoff_search <- bind_rows(lapply(candidate_cutoffs, function(cut) {
    
    tmp <- dat %>%
      mutate(
        group = ifelse(value > cut, "High", "Low"),
        group = factor(group, levels = c("Low", "High"))
      )
    
    low_n <- sum(tmp$group == "Low")
    high_n <- sum(tmp$group == "High")
    
    if (low_n < min_group_n || high_n < min_group_n) {
      return(NULL)
    }
    
    sdiff <- survdiff(Surv(OS_time, OS_event) ~ group, data = tmp)
    logrank_p <- 1 - pchisq(sdiff$chisq, length(sdiff$n) - 1)
    
    cox_fit <- coxph(Surv(OS_time, OS_event) ~ group, data = tmp)
    cox_sum <- summary(cox_fit)
    
    tibble(
      metric = metric,
      cutoff = cut,
      n_samples = n_total,
      low_n = low_n,
      high_n = high_n,
      low_events = sum(tmp$OS_event[tmp$group == "Low"]),
      high_events = sum(tmp$OS_event[tmp$group == "High"]),
      low_median_value = median(tmp$value[tmp$group == "Low"], na.rm = TRUE),
      high_median_value = median(tmp$value[tmp$group == "High"], na.rm = TRUE),
      logrank_p = logrank_p,
      HR_high_vs_low = cox_sum$coefficients[1, "exp(coef)"],
      lower95 = cox_sum$conf.int[1, "lower .95"],
      upper95 = cox_sum$conf.int[1, "upper .95"],
      cox_p = cox_sum$coefficients[1, "Pr(>|z|)"]
    )
  }))
  
  if (nrow(cutoff_search) == 0) {
    stop("没有满足 minprop 要求的 cutoff。")
  }
  
  best_result <- cutoff_search %>%
    arrange(logrank_p) %>%
    slice(1)
  
  best_cut <- best_result$cutoff[1]
  
  best_data <- dat %>%
    mutate(
      group = ifelse(value > best_cut, "High", "Low"),
      group = factor(group, levels = c("Low", "High"))
    )
  
  list(
    cutoff_search = cutoff_search,
    best_result = best_result,
    best_data = best_data
  )
}

best_ratio <- find_best_cutoff_ratio(ratio_df, minprop = 0.25)

bestcut_ratio_result <- best_ratio$best_result
bestcut_ratio_data <- best_ratio$best_data

cat("\n===== Best cutoff result: intrinsic_sen_tam_ratio =====\n")
print(as.data.frame(bestcut_ratio_result))

cat("\n===== Best cutoff group table =====\n")
print(table(bestcut_ratio_data$group))

# ============================================================
# 7. Adjusted Cox
#    Best-cutoff group adjusted by total TAM abundance
# ============================================================

bestcut_ratio_data <- bestcut_ratio_data %>%
  mutate(
    intrinsic_total_tam_z = as.numeric(scale(intrinsic_total_tam))
  )

cox_ratio_unadjusted <- coxph(
  Surv(OS_time, OS_event) ~ group,
  data = bestcut_ratio_data
)

cox_ratio_adjusted <- coxph(
  Surv(OS_time, OS_event) ~ group + intrinsic_total_tam_z,
  data = bestcut_ratio_data
)

extract_cox <- function(fit, model_name) {
  fit_sum <- summary(fit)
  
  tibble(
    model = model_name,
    variable = rownames(fit_sum$coefficients),
    HR = fit_sum$coefficients[, "exp(coef)"],
    lower95 = fit_sum$conf.int[, "lower .95"],
    upper95 = fit_sum$conf.int[, "upper .95"],
    p_value = fit_sum$coefficients[, "Pr(>|z|)"]
  )
}

cox_ratio_results <- bind_rows(
  extract_cox(cox_ratio_unadjusted, "bestcut_ratio_unadjusted"),
  extract_cox(cox_ratio_adjusted, "bestcut_ratio_adjusted_by_total_TAM")
)

cat("\n===== Cox results: best-cutoff ratio =====\n")
print(as.data.frame(cox_ratio_results))

# ============================================================
# 8. Save only key CSV files
# ============================================================

write.csv(
  bestcut_ratio_data %>%
    select(
      sample,
      sample_key,
      intrinsic_sen_tam_abs,
      intrinsic_low_tam_abs,
      intrinsic_total_tam,
      intrinsic_sen_tam_ratio,
      value,
      group,
      OS_time,
      OS_event
    ),
  file = file.path(result_dir, "TCGA_GBM_intrinsic_TAM_ratio_bestcutoff_analysis_table.csv"),
  row.names = FALSE
)

write.csv(
  bestcut_ratio_result,
  file = file.path(result_dir, "TCGA_GBM_intrinsic_TAM_ratio_bestcutoff_result.csv"),
  row.names = FALSE
)

write.csv(
  cox_ratio_results,
  file = file.path(result_dir, "TCGA_GBM_intrinsic_TAM_ratio_bestcutoff_cox_results.csv"),
  row.names = FALSE
)

# ============================================================
# 9. Fixed beautiful KM plot
#    不用 survminer，避免空白 PDF
# ============================================================

format_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001) return("<0.001")
  sprintf("%.3f", p)
}

format_hr <- function(x) {
  if (is.na(x)) return("NA")
  sprintf("%.2f", x)
}

make_km_plot_df <- function(fit, dat) {
  
  s <- summary(fit, censored = TRUE)
  
  plot_df <- data.frame(
    time = s$time,
    surv = s$surv,
    n.risk = s$n.risk,
    n.event = s$n.event,
    n.censor = s$n.censor,
    strata = as.character(s$strata)
  )
  
  plot_df$strata <- gsub("^group=", "", plot_df$strata)
  
  start_df <- dat %>%
    count(group, name = "n.risk") %>%
    transmute(
      time = 0,
      surv = 1,
      n.risk = n.risk,
      n.event = 0,
      n.censor = 0,
      strata = as.character(group)
    )
  
  bind_rows(start_df, plot_df) %>%
    mutate(strata = factor(strata, levels = c("Low", "High")))
}

fit_km <- survfit(Surv(OS_time, OS_event) ~ group, data = bestcut_ratio_data)
km_plot_df <- make_km_plot_df(fit_km, bestcut_ratio_data)

censor_df <- km_plot_df %>%
  filter(n.censor > 0)

km_subtitle <- paste0(
  "Best cutoff = ", signif(bestcut_ratio_result$cutoff[1], 4),
  "; log-rank P = ", format_p(bestcut_ratio_result$logrank_p[1]),
  "; HR = ", format_hr(bestcut_ratio_result$HR_high_vs_low[1]),
  " [", format_hr(bestcut_ratio_result$lower95[1]),
  "-", format_hr(bestcut_ratio_result$upper95[1]), "]"
)

group_counts <- bestcut_ratio_data %>%
  count(group) %>%
  mutate(label = paste0(group, " (n=", n, ")"))

legend_labels <- setNames(
  as.character(group_counts$label),
  as.character(group_counts$group)
)

p_km <- ggplot(km_plot_df, aes(x = time, y = surv, color = strata)) +
  geom_step(linewidth = 1.05) +
  geom_point(
    data = censor_df,
    aes(x = time, y = surv, color = strata),
    shape = 3,
    size = 1.6,
    stroke = 0.7,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = c("Low" = "#3B6FB6", "High" = "#D64A4A"),
    labels = legend_labels,
    drop = FALSE
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25),
    expand = c(0.01, 0.01)
  ) +
  theme_classic(base_size = 13) +
  labs(
    title = "Intrinsic SenMayo-high TAM ratio",
    subtitle = km_subtitle,
    x = "Overall survival time",
    y = "Survival probability",
    color = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 11),
    legend.position = c(0.80, 0.86),
    legend.background = element_blank(),
    axis.line = element_line(linewidth = 0.5),
    axis.text = element_text(color = "black")
  )

print(p_km)

ggsave(
  filename = file.path(result_dir, "KM_bestcutoff_intrinsic_sen_tam_ratio.pdf"),
  plot = p_km,
  width = 6.2,
  height = 4.8
)

# ============================================================
# 10. Cox forest plot
# ============================================================

forest_df <- cox_ratio_results %>%
  filter(variable %in% c("groupHigh", "intrinsic_total_tam_z")) %>%
  mutate(
    term = case_when(
      model == "bestcut_ratio_unadjusted" & variable == "groupHigh" ~
        "High vs Low ratio\nunadjusted",
      model == "bestcut_ratio_adjusted_by_total_TAM" & variable == "groupHigh" ~
        "High vs Low ratio\nadjusted by total TAM",
      variable == "intrinsic_total_tam_z" ~
        "Total TAM\nper 1 SD",
      TRUE ~ variable
    ),
    p_label = sapply(p_value, format_p),
    label = paste0(term, "\nHR=", sprintf("%.2f", HR), ", P=", p_label)
  )

forest_df$label <- factor(forest_df$label, levels = rev(forest_df$label))

p_forest <- ggplot(forest_df, aes(x = HR, y = label)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.6, color = "grey45") +
  geom_errorbarh(aes(xmin = lower95, xmax = upper95), height = 0.18, linewidth = 0.75) +
  geom_point(size = 2.8) +
  scale_x_log10() +
  theme_classic(base_size = 12) +
  labs(
    title = "Cox analysis of intrinsic SenMayo-high TAM ratio",
    x = "Hazard ratio, log scale",
    y = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.text.x = element_text(color = "black"),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank()
  )

print(p_forest)

ggsave(
  filename = file.path(result_dir, "Forest_bestcutoff_intrinsic_sen_tam_ratio.pdf"),
  plot = p_forest,
  width = 7.0,
  height = 4.2
)















#更美观的图
suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(survival)
  library(ggplot2)
})

result_dir <- "/home/sjq/GSE174554 30v30/results/TCGA"

# ============================================================
# 1. 读取或使用当前环境中的 bestcut ratio 数据
# ============================================================

if (!exists("bestcut_ratio_data")) {
  bestcut_ratio_data <- read.csv(
    file.path(result_dir, "TCGA_GBM_intrinsic_TAM_ratio_bestcutoff_analysis_table.csv"),
    check.names = FALSE
  )
}

if (!exists("bestcut_ratio_result")) {
  bestcut_ratio_result <- read.csv(
    file.path(result_dir, "TCGA_GBM_intrinsic_TAM_ratio_bestcutoff_result.csv"),
    check.names = FALSE
  )
}

if (!exists("cox_ratio_results")) {
  cox_ratio_results <- read.csv(
    file.path(result_dir, "TCGA_GBM_intrinsic_TAM_ratio_bestcutoff_cox_results.csv"),
    check.names = FALSE
  )
}

bestcut_ratio_data$group <- factor(
  bestcut_ratio_data$group,
  levels = c("Low", "High")
)

format_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001) return("<0.001")
  sprintf("%.3f", p)
}

format_num <- function(x) {
  sprintf("%.2f", x)
}

# ============================================================
# 2. 更高级的 KM 图：带 censor 标记和简洁 risk table
# ============================================================

fit_km <- survfit(Surv(OS_time, OS_event) ~ group, data = bestcut_ratio_data)

make_km_df <- function(fit, dat) {
  
  s <- summary(fit, censored = TRUE)
  
  km_df <- data.frame(
    time = s$time,
    surv = s$surv,
    n.risk = s$n.risk,
    n.event = s$n.event,
    n.censor = s$n.censor,
    group = gsub("^group=", "", as.character(s$strata))
  )
  
  start_df <- dat %>%
    count(group, name = "n.risk") %>%
    mutate(
      time = 0,
      surv = 1,
      n.event = 0,
      n.censor = 0,
      group = as.character(group)
    )
  
  bind_rows(start_df, km_df) %>%
    mutate(group = factor(group, levels = c("Low", "High")))
}

km_df <- make_km_df(fit_km, bestcut_ratio_data)

censor_df <- km_df %>%
  filter(n.censor > 0)

x_max <- max(bestcut_ratio_data$OS_time, na.rm = TRUE)
x_breaks <- seq(0, ceiling(x_max / 500) * 500, by = 500)
x_breaks <- x_breaks[x_breaks <= ceiling(x_max / 500) * 500]

risk_df <- expand.grid(
  time = x_breaks,
  group = levels(bestcut_ratio_data$group)
) %>%
  as_tibble() %>%
  rowwise() %>%
  mutate(
    n_risk = sum(
      bestcut_ratio_data$OS_time >= time &
        bestcut_ratio_data$group == group,
      na.rm = TRUE
    ),
    y = ifelse(group == "Low", -0.13, -0.22)
  ) %>%
  ungroup()

risk_label_df <- tibble(
  time = -0.07 * x_max,
  group = factor(c("Low", "High"), levels = c("Low", "High")),
  label = c("Low", "High"),
  y = c(-0.13, -0.22)
)

subtitle_text <- paste0(
  "Best cutoff = ", signif(bestcut_ratio_result$cutoff[1], 4),
  "   Log-rank P = ", format_p(bestcut_ratio_result$logrank_p[1]),
  "   HR = ", format_num(bestcut_ratio_result$HR_high_vs_low[1]),
  " [", format_num(bestcut_ratio_result$lower95[1]),
  "–", format_num(bestcut_ratio_result$upper95[1]), "]"
)

p_km_pub <- ggplot(km_df, aes(x = time, y = surv, color = group)) +
  geom_step(linewidth = 1.15, lineend = "round") +
  geom_point(
    data = censor_df,
    aes(x = time, y = surv),
    shape = 124,
    size = 3.2,
    stroke = 0.8,
    show.legend = FALSE
  ) +
  geom_text(
    data = risk_df,
    aes(x = time, y = y, label = n_risk, color = group),
    size = 3.4,
    show.legend = FALSE
  ) +
  geom_text(
    data = risk_label_df,
    aes(x = time, y = y, label = label, color = group),
    hjust = 0,
    size = 3.6,
    fontface = "bold",
    show.legend = FALSE
  ) +
  annotate(
    "text",
    x = -0.07 * x_max,
    y = -0.04,
    label = "Number at risk",
    hjust = 0,
    size = 3.6,
    fontface = "bold"
  ) +
  scale_color_manual(
    values = c("Low" = "#2F6DAE", "High" = "#B23A48"),
    labels = c(
      paste0("Low ratio (n=", sum(bestcut_ratio_data$group == "Low"), ")"),
      paste0("High ratio (n=", sum(bestcut_ratio_data$group == "High"), ")")
    ),
    drop = FALSE
  ) +
  scale_y_continuous(
    limits = c(-0.28, 1.02),
    breaks = seq(0, 1, 0.25),
    labels = sprintf("%.2f", seq(0, 1, 0.25)),
    expand = c(0.01, 0.01)
  ) +
  scale_x_continuous(
    breaks = x_breaks,
    limits = c(-0.10 * x_max, max(x_breaks)),
    expand = c(0.01, 0.01)
  ) +
  theme_classic(base_size = 13) +
  labs(
    title = "Intrinsic SenMayo-high TAM ratio",
    subtitle = subtitle_text,
    x = "Overall survival time",
    y = "Survival probability",
    color = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0),
    plot.subtitle = element_text(size = 11.5, hjust = 0),
    legend.position = c(0.77, 0.86),
    legend.background = element_blank(),
    legend.text = element_text(size = 10.5),
    axis.title = element_text(size = 12.5),
    axis.text = element_text(color = "black", size = 10.5),
    axis.line = element_line(linewidth = 0.55),
    axis.ticks = element_line(linewidth = 0.45),
    plot.margin = margin(8, 16, 8, 16)
  )

print(p_km_pub)

ggsave(
  filename = file.path(result_dir, "KM_bestcutoff_intrinsic_sen_tam_ratio_pub.pdf"),
  plot = p_km_pub,
  width = 7.2,
  height = 5.6
)

# ============================================================
# 3. 更高级的 Cox forest 图
#    主图只保留 ratio 的 unadjusted 和 adjusted 结果
# ============================================================

forest_df <- cox_ratio_results %>%
  filter(variable == "groupHigh") %>%
  mutate(
    model_label = case_when(
      model == "bestcut_ratio_unadjusted" ~ "Unadjusted",
      model == "bestcut_ratio_adjusted_by_total_TAM" ~ "Adjusted for total TAM",
      TRUE ~ model
    ),
    model_label = factor(model_label, levels = c("Adjusted for total TAM", "Unadjusted")),
    HR_label = paste0(
      sprintf("%.2f", HR),
      " (", sprintf("%.2f", lower95),
      "–", sprintf("%.2f", upper95), ")"
    ),
    p_label = sapply(p_value, format_p)
  )

x_min <- min(forest_df$lower95, na.rm = TRUE) * 0.85
x_max <- max(forest_df$upper95, na.rm = TRUE) * 1.15

p_forest_pub <- ggplot(forest_df, aes(x = HR, y = model_label)) +
  annotate(
    "rect",
    xmin = 1,
    xmax = Inf,
    ymin = -Inf,
    ymax = Inf,
    fill = "#B23A48",
    alpha = 0.035
  ) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    linewidth = 0.65,
    color = "grey45"
  ) +
  geom_errorbarh(
    aes(xmin = lower95, xmax = upper95),
    height = 0.16,
    linewidth = 0.85,
    color = "grey20"
  ) +
  geom_point(
    size = 3.4,
    shape = 21,
    fill = "#B23A48",
    color = "white",
    stroke = 0.7
  ) +
  geom_text(
    aes(
      x = x_max,
      label = paste0("HR ", HR_label, "   P=", p_label)
    ),
    hjust = 1,
    size = 3.7,
    color = "black"
  ) +
  scale_x_log10(
    limits = c(x_min, x_max),
    breaks = c(0.75, 1.00, 1.50, 2.00, 2.50, 3.00),
    labels = c("0.75", "1.00", "1.50", "2.00", "2.50", "3.00")
  ) +
  theme_classic(base_size = 13) +
  labs(
    title = "Cox analysis of intrinsic SenMayo-high TAM ratio",
    subtitle = "High versus low group defined by best cutoff",
    x = "Hazard ratio, log scale",
    y = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 15, hjust = 0),
    plot.subtitle = element_text(size = 11.5, hjust = 0),
    axis.title.x = element_text(size = 12.5),
    axis.text.x = element_text(color = "black", size = 10.5),
    axis.text.y = element_text(color = "black", size = 11.5, face = "bold"),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.35),
    plot.margin = margin(8, 20, 8, 10)
  )

print(p_forest_pub)

ggsave(
  filename = file.path(result_dir, "Forest_bestcutoff_intrinsic_sen_tam_ratio_pub.pdf"),
  plot = p_forest_pub,
  width = 7.2,
  height = 3.8
)

cat("\nSaved publication-style plots:\n")
cat(file.path(result_dir, "KM_bestcutoff_intrinsic_sen_tam_ratio_pub.pdf"), "\n")
cat(file.path(result_dir, "Forest_bestcutoff_intrinsic_sen_tam_ratio_pub.pdf"), "\n")




