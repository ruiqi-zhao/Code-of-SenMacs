# ============================================================
# 在 R 里创建并后台运行 DoubletFinder 脚本
# ============================================================

result_dir <- "/home/sjq/GSE174554 30v30/results"
table_dir <- file.path(result_dir, "tables")
rds_dir <- file.path(result_dir, "rds")
log_dir <- file.path(result_dir, "logs")

dir.create(result_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(rds_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)

script_file <- file.path(result_dir, "run_doubletfinder_from_QC.R")
log_file <- file.path(log_dir, "run_doubletfinder_from_QC.log")

script_text <- '
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(DoubletFinder)
})

set.seed(1234)

qc_rds <- "/home/sjq/GSE174554 30v30/GSE174554/GSE174554_30paired_snRNA_Seurat/analysis_29paired/rds/GSE174554_after_cell_QC.rds"
result_dir <- "/home/sjq/GSE174554 30v30/results"
table_dir <- file.path(result_dir, "tables")
rds_dir <- file.path(result_dir, "rds")
log_dir <- file.path(result_dir, "logs")

dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(rds_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)

stopifnot(file.exists(qc_rds))

cat("Reading QC RDS...\\n")
gse_qc <- readRDS(qc_rds)
DefaultAssay(gse_qc) <- "RNA"

gse_qc$progression <- factor(gse_qc$progression, levels = c("Primary", "Recurrent"))
gse_qc$pair <- droplevels(factor(gse_qc$pair))
gse_qc$sample_uid <- droplevels(factor(gse_qc$sample_uid))
gse_qc$library_id <- droplevels(factor(gse_qc$library_id))
gse_qc$batch <- droplevels(factor(gse_qc$batch))

if (packageVersion("SeuratObject") >= "5.0.0") {
  if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
    gse_qc <- JoinLayers(gse_qc, assay = "RNA")
  }
}

gse_qc@reductions <- list()
gse_qc@graphs <- list()
gse_qc@neighbors <- list()
gse_qc@commands <- list()

old_cluster_cols <- grep(
  "^RNA_snn_res\\\\.|^SCT_snn_res\\\\.|^integrated_snn_res\\\\.|^seurat_clusters$|^cluster_res_",
  colnames(gse_qc@meta.data),
  value = TRUE
)

if (length(old_cluster_cols) > 0) {
  gse_qc@meta.data <- gse_qc@meta.data[
    ,
    setdiff(colnames(gse_qc@meta.data), old_cluster_cols),
    drop = FALSE
  ]
}

Idents(gse_qc) <- "progression"

cat("QC object loaded. Cells: ", ncol(gse_qc), "\\n")

df_get <- function(fun1, fun2) {
  ns <- asNamespace("DoubletFinder")
  if (exists(fun1, envir = ns, inherits = FALSE)) return(get(fun1, envir = ns))
  if (exists(fun2, envir = ns, inherits = FALSE)) return(get(fun2, envir = ns))
  stop("Cannot find DoubletFinder function: ", fun1, " or ", fun2)
}

df_paramSweep <- df_get("paramSweep_v3", "paramSweep")
df_doubletFinder <- df_get("doubletFinder_v3", "doubletFinder")
df_summarizeSweep <- get("summarizeSweep", envir = asNamespace("DoubletFinder"))
df_findPK <- get("find.pK", envir = asNamespace("DoubletFinder"))
df_modelHomotypic <- get("modelHomotypic", envir = asNamespace("DoubletFinder"))

estimate_doublet_rate_10x <- function(n_cells) {
  ref_cells <- c(500, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000)
  ref_rate  <- c(0.004, 0.008, 0.016, 0.023, 0.031, 0.039, 0.046, 0.054, 0.061, 0.069, 0.076)
  rate <- approx(ref_cells, ref_rate, xout = n_cells, rule = 2)$y
  rate <- max(rate, 0.004)
  rate <- min(rate, 0.10)
  rate
}

run_df_one_library <- function(lib_id, obj_all) {
  cat("\\n==============================\\n")
  cat("Running library:", lib_id, "\\n")
  cat("==============================\\n")
  
  cells_use <- rownames(obj_all@meta.data)[as.character(obj_all$library_id) == lib_id]
  obj <- subset(obj_all, cells = cells_use)
  DefaultAssay(obj) <- "RNA"
  
  if (packageVersion("SeuratObject") >= "5.0.0") {
    if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
      obj <- JoinLayers(obj, assay = "RNA")
    }
  }
  
  n_cells <- ncol(obj)
  
  meta_base <- obj@meta.data %>%
    tibble::rownames_to_column("cell") %>%
    dplyr::select(
      cell, library_id, sample_uid, pair, progression, batch,
      nCount_RNA, nFeature_RNA, percent.mt
    )
  
  if (n_cells < 100) {
    pred <- meta_base %>%
      dplyr::mutate(
        DoubletFinder_pANN = NA_real_,
        DoubletFinder_classification = "Not_run_low_ncells",
        DoubletFinder_run_status = "not_run_low_ncells",
        DoubletFinder_pN = NA_real_,
        DoubletFinder_pK = NA_real_,
        DoubletFinder_expected_rate = NA_real_,
        DoubletFinder_nExp_raw = NA_integer_,
        DoubletFinder_homotypic_prop = NA_real_,
        DoubletFinder_nExp_adj = NA_integer_
      )
    
    summary <- tibble::tibble(
      library_id = lib_id,
      n_cells = n_cells,
      run_status = "not_run_low_ncells",
      pN = NA_real_,
      pK = NA_real_,
      expected_rate = NA_real_,
      nExp_raw = NA_integer_,
      homotypic_prop = NA_real_,
      nExp_adj = NA_integer_,
      n_singlet = NA_integer_,
      n_doublet = NA_integer_,
      doublet_rate_called = NA_real_
    )
    
    return(list(pred = pred, summary = summary))
  }
  
  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 20, verbose = FALSE)
  
  pcs_use <- 1:10
  pN_use <- 0.25
  
  pK_use <- tryCatch({
    sweep_res <- tryCatch(
      df_paramSweep(obj, PCs = pcs_use, sct = FALSE, num.cores = 1),
      error = function(e) df_paramSweep(obj, PCs = pcs_use, sct = FALSE)
    )
    sweep_stats <- df_summarizeSweep(sweep_res, GT = FALSE)
    bcmvn <- df_findPK(sweep_stats)
    bcmvn$pK_numeric <- as.numeric(as.character(bcmvn$pK))
    bcmvn$pK_numeric[which.max(bcmvn$BCmetric)]
  }, error = function(e) {
    cat("pK sweep failed, use fallback pK=0.09. Error:", conditionMessage(e), "\\n")
    0.09
  })
  
  obj <- FindNeighbors(obj, dims = pcs_use, verbose = FALSE)
  obj <- FindClusters(obj, resolution = 0.5, verbose = FALSE)
  
  homotypic_prop <- df_modelHomotypic(obj$seurat_clusters)
  expected_rate <- estimate_doublet_rate_10x(n_cells)
  nExp_raw <- round(expected_rate * n_cells)
  nExp_adj <- round(nExp_raw * (1 - homotypic_prop))
  nExp_adj <- max(nExp_adj, 1)
  
  obj <- df_doubletFinder(
    obj,
    PCs = pcs_use,
    pN = pN_use,
    pK = pK_use,
    nExp = nExp_adj,
    reuse.pANN = FALSE,
    sct = FALSE
  )
  
  class_col <- tail(grep("^DF.classifications", colnames(obj@meta.data), value = TRUE), 1)
  pANN_col <- tail(grep("^pANN", colnames(obj@meta.data), value = TRUE), 1)
  
  if (length(class_col) == 0 || length(pANN_col) == 0) {
    stop("DoubletFinder output columns not found in library: ", lib_id)
  }
  
  pred <- obj@meta.data %>%
    tibble::rownames_to_column("cell") %>%
    dplyr::select(
      cell, library_id, sample_uid, pair, progression, batch,
      nCount_RNA, nFeature_RNA, percent.mt,
      DoubletFinder_pANN = dplyr::all_of(pANN_col),
      DoubletFinder_classification = dplyr::all_of(class_col)
    ) %>%
    dplyr::mutate(
      DoubletFinder_classification = as.character(DoubletFinder_classification),
      DoubletFinder_run_status = "run_success",
      DoubletFinder_pN = pN_use,
      DoubletFinder_pK = pK_use,
      DoubletFinder_expected_rate = expected_rate,
      DoubletFinder_nExp_raw = nExp_raw,
      DoubletFinder_homotypic_prop = homotypic_prop,
      DoubletFinder_nExp_adj = nExp_adj
    )
  
  summary <- pred %>%
    dplyr::summarise(
      library_id = lib_id,
      n_cells = n_cells,
      run_status = "run_success",
      pN = pN_use,
      pK = pK_use,
      expected_rate = expected_rate,
      nExp_raw = nExp_raw,
      homotypic_prop = homotypic_prop,
      nExp_adj = nExp_adj,
      n_singlet = sum(DoubletFinder_classification == "Singlet", na.rm = TRUE),
      n_doublet = sum(DoubletFinder_classification == "Doublet", na.rm = TRUE),
      doublet_rate_called = n_doublet / n_cells * 100,
      .groups = "drop"
    )
  
  rm(obj)
  gc()
  list(pred = pred, summary = summary)
}

library_ids <- sort(unique(as.character(gse_qc$library_id)))
cat("Libraries:", length(library_ids), "\\n")

df_results <- lapply(library_ids, run_df_one_library, obj_all = gse_qc)

doubletfinder_predictions <- dplyr::bind_rows(lapply(df_results, function(x) x$pred))
doubletfinder_summary_by_library <- dplyr::bind_rows(lapply(df_results, function(x) x$summary))

readr::write_csv(
  doubletfinder_predictions,
  file.path(table_dir, "DoubletFinder_predictions_by_library.csv")
)

readr::write_csv(
  doubletfinder_summary_by_library,
  file.path(table_dir, "DoubletFinder_summary_by_library.csv")
)

idx <- match(rownames(gse_qc@meta.data), doubletfinder_predictions$cell)
if (any(is.na(idx))) stop("Some cells missing in DoubletFinder prediction table.")

gse_qc$DoubletFinder_pANN <- doubletfinder_predictions$DoubletFinder_pANN[idx]
gse_qc$DoubletFinder_classification <- doubletfinder_predictions$DoubletFinder_classification[idx]
gse_qc$DoubletFinder_run_status <- doubletfinder_predictions$DoubletFinder_run_status[idx]
gse_qc$DoubletFinder_pK <- doubletfinder_predictions$DoubletFinder_pK[idx]
gse_qc$DoubletFinder_expected_rate <- doubletfinder_predictions$DoubletFinder_expected_rate[idx]
gse_qc$DoubletFinder_nExp_adj <- doubletfinder_predictions$DoubletFinder_nExp_adj[idx]

filter_summary <- tibble::tibble(
  step = c("before_DoubletFinder_filter", "after_DoubletFinder_singlet_filter"),
  n_cells = c(ncol(gse_qc), sum(gse_qc$DoubletFinder_classification != "Doublet", na.rm = TRUE)),
  n_pairs = c(
    dplyr::n_distinct(gse_qc$pair),
    dplyr::n_distinct(gse_qc$pair[gse_qc$DoubletFinder_classification != "Doublet"])
  ),
  n_samples = c(
    dplyr::n_distinct(gse_qc$sample_uid),
    dplyr::n_distinct(gse_qc$sample_uid[gse_qc$DoubletFinder_classification != "Doublet"])
  ),
  n_libraries = c(
    dplyr::n_distinct(gse_qc$library_id),
    dplyr::n_distinct(gse_qc$library_id[gse_qc$DoubletFinder_classification != "Doublet"])
  ),
  primary_cells = c(
    sum(gse_qc$progression == "Primary"),
    sum(gse_qc$progression == "Primary" & gse_qc$DoubletFinder_classification != "Doublet")
  ),
  recurrent_cells = c(
    sum(gse_qc$progression == "Recurrent"),
    sum(gse_qc$progression == "Recurrent" & gse_qc$DoubletFinder_classification != "Doublet")
  )
)

readr::write_csv(
  filter_summary,
  file.path(table_dir, "DoubletFinder_filter_summary.csv")
)

cells_singlet <- rownames(gse_qc@meta.data)[gse_qc$DoubletFinder_classification != "Doublet"]

gse_qc_singlet <- subset(gse_qc, cells = cells_singlet)

gse_qc_singlet$progression <- factor(gse_qc_singlet$progression, levels = c("Primary", "Recurrent"))
gse_qc_singlet$pair <- droplevels(factor(gse_qc_singlet$pair))
gse_qc_singlet$sample_uid <- droplevels(factor(gse_qc_singlet$sample_uid))
gse_qc_singlet$library_id <- droplevels(factor(gse_qc_singlet$library_id))
gse_qc_singlet$batch <- droplevels(factor(gse_qc_singlet$batch))

gse_qc_singlet@reductions <- list()
gse_qc_singlet@graphs <- list()
gse_qc_singlet@neighbors <- list()
gse_qc_singlet@commands <- list()

DefaultAssay(gse_qc_singlet) <- "RNA"
Idents(gse_qc_singlet) <- "progression"

pair_check_after_doublet <- gse_qc_singlet@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::distinct(pair, progression, sample_uid) %>%
  dplyr::count(pair, progression, name = "n_samples") %>%
  tidyr::pivot_wider(
    names_from = progression,
    values_from = n_samples,
    values_fill = 0
  ) %>%
  dplyr::mutate(
    pair_num = as.numeric(stringr::str_remove(as.character(pair), "pair_")),
    complete_pair = Primary >= 1 & Recurrent >= 1
  ) %>%
  dplyr::arrange(pair_num)

readr::write_csv(
  pair_check_after_doublet,
  file.path(table_dir, "DoubletFinder_pair_check_after_singlet_filter.csv")
)

saveRDS(
  gse_qc_singlet,
  file.path(rds_dir, "GSE174554_after_QC_DoubletFinder_singlets_no_dimred.rds")
)

sink(file.path(log_dir, "sessionInfo_DoubletFinder.txt"))
print(sessionInfo())
sink()

cat("\\nDone.\\n")
cat("Saved singlet RDS:\\n")
cat(file.path(rds_dir, "GSE174554_after_QC_DoubletFinder_singlets_no_dimred.rds"), "\\n")
cat("\\nFilter summary:\\n")
print(as.data.frame(filter_summary), row.names = FALSE)
'

writeLines(script_text, script_file)

cat("Script written to:\n", script_file, "\n")
cat("Log will be written to:\n", log_file, "\n")

# ============================================================
# 后台运行 DoubletFinder 脚本
# 仅保留一次 nohup 启动，避免同一脚本被重复提交。
# ============================================================

script_file <- "/home/sjq/GSE174554 30v30/results/run_doubletfinder_from_QC.R"
log_file <- "/home/sjq/GSE174554 30v30/results/logs/run_doubletfinder_from_QC.log"

dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)

stopifnot(file.exists(script_file))

cmd <- paste(
  "nohup Rscript",
  shQuote(script_file),
  ">",
  shQuote(log_file),
  "2>&1"
)

cat("Run command:\n")
cat(cmd, "\n")

system2(
  command = "sh",
  args = c("-c", shQuote(cmd)),
  wait = FALSE
)



file.exists(log_file)

x <- readLines("/home/sjq/GSE174554 30v30/results/logs/run_doubletfinder_from_QC.log", warn = FALSE)

grep("Running library:", x, value = TRUE)
length(grep("Running library:", x))

singlet_rds <- "/home/sjq/GSE174554 30v30/results/rds/GSE174554_after_QC_DoubletFinder_singlets_no_dimred.rds"

file.exists(singlet_rds)
file.info(singlet_rds)[, c("size", "mtime")]











suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(ggplot2)
})

result_dir <- "/home/sjq/GSE174554 30v30/results"
table_dir <- file.path(result_dir, "tables")

pred_file <- file.path(table_dir, "DoubletFinder_predictions_by_library.csv")
lib_file <- file.path(table_dir, "DoubletFinder_summary_by_library.csv")
filter_file <- file.path(table_dir, "DoubletFinder_filter_summary.csv")
pair_file <- file.path(table_dir, "DoubletFinder_pair_check_after_singlet_filter.csv")

stopifnot(file.exists(pred_file))
stopifnot(file.exists(lib_file))
stopifnot(file.exists(filter_file))
stopifnot(file.exists(pair_file))

df_pred <- readr::read_csv(pred_file, show_col_types = FALSE)
df_lib <- readr::read_csv(lib_file, show_col_types = FALSE)
df_filter <- readr::read_csv(filter_file, show_col_types = FALSE)
df_pair <- readr::read_csv(pair_file, show_col_types = FALSE)

df_pred <- df_pred %>%
  dplyr::mutate(
    is_doublet = DoubletFinder_classification == "Doublet",
    progression = factor(progression, levels = c("Primary", "Recurrent"))
  )

cat("Prediction cells:", nrow(df_pred), "\n")
cat("Libraries:", dplyr::n_distinct(df_pred$library_id), "\n")
cat("Samples:", dplyr::n_distinct(df_pred$sample_uid), "\n")
cat("Pairs:", dplyr::n_distinct(df_pred$pair), "\n")




cat("\n===== DoubletFinder filter summary =====\n")
print(as.data.frame(df_filter), row.names = FALSE)

overall_class <- df_pred %>%
  dplyr::count(DoubletFinder_classification, name = "n_cells") %>%
  dplyr::mutate(
    pct_cells = n_cells / sum(n_cells) * 100
  ) %>%
  dplyr::arrange(dplyr::desc(n_cells))

cat("\n===== Overall DoubletFinder classification =====\n")
print(as.data.frame(overall_class), row.names = FALSE)



sample_doublet_summary <- df_pred %>%
  dplyr::group_by(pair, progression, sample_uid) %>%
  dplyr::summarise(
    n_cells_before = dplyr::n(),
    n_doublet = sum(is_doublet, na.rm = TRUE),
    n_singlet = sum(!is_doublet, na.rm = TRUE),
    doublet_rate_pct = n_doublet / n_cells_before * 100,
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    pair_num = as.numeric(stringr::str_remove(as.character(pair), "pair_"))
  ) %>%
  dplyr::arrange(n_singlet)

cat("\n===== Lowest singlet samples =====\n")
print(as.data.frame(dplyr::slice_head(sample_doublet_summary, n = 20)), row.names = FALSE)

cat("\n===== Highest sample doublet rates =====\n")
sample_high_doublet <- sample_doublet_summary %>%
  dplyr::arrange(dplyr::desc(doublet_rate_pct)) %>%
  dplyr::slice_head(n = 20)

print(as.data.frame(sample_high_doublet), row.names = FALSE)



# ============================================================
# 1. progression / batch 偏倚
# ============================================================

doublet_by_progression <- df_pred %>%
  dplyr::group_by(progression) %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    n_doublet = sum(is_doublet, na.rm = TRUE),
    n_singlet = sum(!is_doublet, na.rm = TRUE),
    doublet_rate_pct = n_doublet / n_cells * 100,
    median_nCount_RNA = median(nCount_RNA, na.rm = TRUE),
    median_nFeature_RNA = median(nFeature_RNA, na.rm = TRUE),
    .groups = "drop"
  )

doublet_by_batch <- df_pred %>%
  dplyr::group_by(batch) %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    n_doublet = sum(is_doublet, na.rm = TRUE),
    n_singlet = sum(!is_doublet, na.rm = TRUE),
    doublet_rate_pct = n_doublet / n_cells * 100,
    median_nCount_RNA = median(nCount_RNA, na.rm = TRUE),
    median_nFeature_RNA = median(nFeature_RNA, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n===== Doublet rate by progression =====\n")
print(as.data.frame(doublet_by_progression), row.names = FALSE)

cat("\n===== Doublet rate by batch =====\n")
print(as.data.frame(doublet_by_batch), row.names = FALSE)


# ============================================================
# 2. library-level doublet rate 是否异常
# ============================================================

lib_rate_summary <- df_lib %>%
  dplyr::summarise(
    n_libraries = dplyr::n(),
    min_rate = min(doublet_rate_called, na.rm = TRUE),
    q25_rate = quantile(doublet_rate_called, 0.25, na.rm = TRUE),
    median_rate = median(doublet_rate_called, na.rm = TRUE),
    mean_rate = mean(doublet_rate_called, na.rm = TRUE),
    q75_rate = quantile(doublet_rate_called, 0.75, na.rm = TRUE),
    max_rate = max(doublet_rate_called, na.rm = TRUE)
  )

top_high_doublet_libs <- df_lib %>%
  dplyr::arrange(dplyr::desc(doublet_rate_called)) %>%
  dplyr::select(
    library_id,
    n_cells,
    expected_rate,
    nExp_raw,
    homotypic_prop,
    nExp_adj,
    n_singlet,
    n_doublet,
    doublet_rate_called,
    pK
  ) %>%
  dplyr::slice_head(n = 15)

cat("\n===== Library-level doublet rate summary =====\n")
print(as.data.frame(lib_rate_summary), row.names = FALSE)

cat("\n===== Top high-doublet libraries =====\n")
print(as.data.frame(top_high_doublet_libs), row.names = FALSE)


# ============================================================
# 3. 去双细胞后 pair 是否完整
# ============================================================

incomplete_pairs <- df_pair %>%
  dplyr::filter(!complete_pair)

cat("\n===== Incomplete pairs after doublet removal =====\n")
print(as.data.frame(incomplete_pairs), row.names = FALSE)


# ============================================================
# 4. doublet 是否确实具有更高 UMI / gene 数
# ============================================================

qc_by_doublet_class <- df_pred %>%
  dplyr::filter(DoubletFinder_classification %in% c("Singlet", "Doublet")) %>%
  dplyr::group_by(DoubletFinder_classification) %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    median_nCount_RNA = median(nCount_RNA, na.rm = TRUE),
    median_nFeature_RNA = median(nFeature_RNA, na.rm = TRUE),
    median_percent_mt = median(percent.mt, na.rm = TRUE),
    median_pANN = median(DoubletFinder_pANN, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n===== QC metrics by DoubletFinder class =====\n")
print(as.data.frame(qc_by_doublet_class), row.names = FALSE)


# ============================================================
# 5. 最终判断表
# ============================================================

decision_table <- tibble::tibble(
  check_item = c(
    "Overall doublet rate < 5%",
    "All pairs retained",
    "All samples retained",
    "All libraries retained",
    "No sample has <100 singlets",
    "Max sample doublet rate < 10%",
    "Doublets have higher median nCount_RNA",
    "Doublets have higher median nFeature_RNA"
  ),
  result = c(
    overall_class$pct_cells[overall_class$DoubletFinder_classification == "Doublet"] < 5,
    df_filter$n_pairs[df_filter$step == "after_DoubletFinder_singlet_filter"] ==
      df_filter$n_pairs[df_filter$step == "before_DoubletFinder_filter"],
    df_filter$n_samples[df_filter$step == "after_DoubletFinder_singlet_filter"] ==
      df_filter$n_samples[df_filter$step == "before_DoubletFinder_filter"],
    df_filter$n_libraries[df_filter$step == "after_DoubletFinder_singlet_filter"] ==
      df_filter$n_libraries[df_filter$step == "before_DoubletFinder_filter"],
    min(sample_doublet_summary$n_singlet, na.rm = TRUE) >= 100,
    max(sample_doublet_summary$doublet_rate_pct, na.rm = TRUE) < 10,
    qc_by_doublet_class$median_nCount_RNA[
      qc_by_doublet_class$DoubletFinder_classification == "Doublet"
    ] >
      qc_by_doublet_class$median_nCount_RNA[
        qc_by_doublet_class$DoubletFinder_classification == "Singlet"
      ],
    qc_by_doublet_class$median_nFeature_RNA[
      qc_by_doublet_class$DoubletFinder_classification == "Doublet"
    ] >
      qc_by_doublet_class$median_nFeature_RNA[
        qc_by_doublet_class$DoubletFinder_classification == "Singlet"
      ]
  )
)

cat("\n===== DoubletFinder QC decision table =====\n")
print(as.data.frame(decision_table), row.names = FALSE)



#完成后的RDS是：
#/home/sjq/GSE174554 30v30/results/rds/GSE174554_after_QC_DoubletFinder_singlets_no_dimred.rds