library(Seurat)      # 用于创建和合并 Seurat 对象
library(Matrix)      # 用于读取稀疏矩阵 matrix.mtx
library(tidyverse)   # 包含 dplyr、readr、stringr、purrr 等常用整理工具


# =========================
# 1. 设置数据路径和输出路径
# =========================

# 这是你的服务器数据目录。
# 注意：路径中有空格 "GSE174554 30v30"，在 R 字符串里这样写没有问题。
data_dir <- "/home/sjq/GSE174554 30v30/GSE174554"

# 这是输出目录。
# 后面生成的 metadata 表、library 文件映射表、Seurat RDS 都会放到这里。
out_dir <- file.path(data_dir, "GSE174554_30paired_snRNA_Seurat")

# 如果输出目录不存在，就自动创建。
# recursive = TRUE 表示如果上级目录不存在也一起创建。
# showWarnings = FALSE 表示目录已经存在时不报警。
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 检查 data_dir 是否真的存在。
# 如果路径写错，这里会直接报错，防止后面白跑。
stopifnot(dir.exists(data_dir))


# =========================
# 2. 写入 30 个配对 snRNA 样本的分组信息
# =========================
# 这里的信息来自你下载的 Series Matrix 文件。
# 每一行代表一个生物样本。
# pair       = 配对编号
# progression = Primary 或 Recurrent
# SF         = 标本编号
# GSM        = GEO 样本编号
#
# 注意：
# pair 10 有 1 个 Primary + 2 个 Recurrent
# pair 11 有 1 个 Primary + 2 个 Recurrent
# pair 39 有 1 个 Primary + 2 个 Recurrent

sample_meta <- read_csv(
  I("
pair,progression,SF,GSM
1,Primary,SF9871,GSM5319575
1,Recurrent,SF10108,GSM5319534
9,Primary,SF10099,GSM5319503
9,Recurrent,SF10441,GSM5319536
10,Primary,SF4849,GSM5319525
10,Recurrent,SF6118,GSM5319566
10,Recurrent,SF6118v2,GSM6199409
11,Primary,SF5581,GSM5319526
11,Recurrent,SF9715,GSM5319533
11,Recurrent,SF9715v2,GSM6199405
12,Primary,SF11780,GSM5319509
12,Recurrent,SF12243,GSM5319565
13,Primary,SF10592,GSM5319541
13,Recurrent,SF11857,GSM5319561
14,Primary,SF3996,GSM5319522
14,Recurrent,SF4449,GSM5319576
15,Primary,SF6809,GSM5319527
15,Recurrent,SF7025,GSM5319555
16,Primary,SF9358,GSM5319530
16,Recurrent,SF9962,GSM5319568
17,Primary,SF7307,GSM5319528
17,Recurrent,SF7388,GSM5319557
19,Primary,SF10432,GSM5319504
19,Recurrent,SF11248,GSM5319539
20,Primary,SF9372,GSM5319531
20,Recurrent,SF10433,GSM5319535
21,Primary,SF4810,GSM5319524
21,Recurrent,SF6098,GSM5319552
22,Primary,SF4209,GSM5319523
22,Recurrent,SF4324,GSM5319572
23,Primary,SF11587,GSM5319508
23,Recurrent,SF11981,GSM5319573
24,Primary,SF1199,GSM5319513
24,Recurrent,SF1343,GSM5319546
25,Primary,SF2777,GSM5319518
25,Recurrent,SF2979,GSM5319548
26,Primary,SF2501,GSM5319517
26,Recurrent,SF2628,GSM5319547
27,Primary,SF2990,GSM5319519
27,Recurrent,SF3073,GSM5319549
28,Primary,SF11082,GSM5319506
28,Recurrent,SF11488,GSM5319562
29,Primary,SF3391,GSM5319521
29,Recurrent,SF3448,GSM5319551
30,Primary,SF11916,GSM5319511
30,Recurrent,SF12382,GSM5319543
31,Primary,SF11815,GSM5319510
31,Recurrent,SF12408,GSM5319560
32,Primary,SF3076,GSM5319520
32,Recurrent,SF3243,GSM5319550
33,Primary,SF8963,GSM5319529
33,Recurrent,SF12165,GSM5319567
35,Primary,SF10857,GSM5319505
35,Recurrent,SF12008,GSM5319542
37,Primary,SF9494,GSM5319532
37,Recurrent,SF9798,GSM5319559
39,Primary,SF11873,GSM6199404
39,Recurrent,SF12407,GSM5319563
39,Recurrent,SF12754,GSM5319574
40,Primary,SF11344,GSM5319507
40,Recurrent,SF12460,GSM5319545
41,Primary,SF12115,GSM5319514
41,Recurrent,SF12751,GSM5319569
  "),
  show_col_types = FALSE
)

# 给 pair 加上前缀，避免后面 R 把它误认为纯数字。
# 例如 9 变成 pair_9。
sample_meta <- sample_meta %>%
  mutate(
    pair = paste0("pair_", pair),
    
    # 把 progression 设置成因子，顺序固定为 Primary 在前，Recurrent 在后。
    progression = factor(progression, levels = c("Primary", "Recurrent")),
    
    # sample_uid 是一个唯一样本名，后面做 pseudobulk 或分组很方便。
    sample_uid = paste(GSM, SF, sep = "_")
  ) %>%
  
  # 按 pair 和 progression 分组。
  group_by(pair, progression) %>%
  
  # 给同一 pair 同一 progression 下的样本编号。
  # 例如 pair_10 有两个 Recurrent，会得到 progression_rep = 1 和 2。
  mutate(progression_rep = row_number()) %>%
  
  # 取消上面的分组。
  ungroup() %>%
  
  # 重新按 pair 分组，用来统计每个 pair 有几个 Primary 和几个 Recurrent。
  group_by(pair) %>%
  
  # 统计每个 pair 中 Primary 和 Recurrent 的数量。
  mutate(
    n_primary = sum(progression == "Primary"),
    n_recurrent = sum(progression == "Recurrent"),
    
    # 标记这个 pair 是否有多个复发样本。
    multi_recurrent = n_recurrent > 1
  ) %>%
  
  # 再次取消分组，避免影响后续操作。
  ungroup()

# 把样本分组表保存下来。
write_csv(
  sample_meta,
  file.path(out_dir, "GSE174554_30paired_snRNA_sample_metadata.csv")
)

sample_meta %>%
  dplyr::count(pair, progression) %>%
  tidyr::pivot_wider(
    names_from = progression,
    values_from = n,
    values_fill = 0
  ) %>%
  print(n = Inf)





find_side_file <- function(dir_name, library_id, suffix) {
  candidates <- file.path(
    dir_name,
    paste0(library_id, "_", suffix, c(".gz", ""))
  )
  hit <- candidates[file.exists(candidates)]
  if (length(hit) == 0) return(NA_character_)
  return(hit[1])
}

matrix_files <- list.files(
  path = data_dir,
  pattern = "_matrix\\.mtx(\\.gz)?$",
  full.names = TRUE,
  recursive = TRUE
)

matrix_files <- matrix_files[!file.info(matrix_files)$isdir]

length(matrix_files)
head(basename(matrix_files), 20)
library_table <- tibble(matrix_file = matrix_files) %>%
  mutate(
    file = basename(matrix_file),
    dir_name = dirname(matrix_file),
    library_id = str_remove(file, "_matrix\\.mtx(\\.gz)?$"),
    GSM = str_extract(library_id, "^GSM\\d+"),
    SF_from_file = str_extract(library_id, "SF\\d+(?:v2)?"),
    batch = coalesce(str_extract(library_id, "batch\\d+"), "batch1"),
    barcodes_file = purrr::map2_chr(
      dir_name,
      library_id,
      find_side_file,
      suffix = "barcodes.tsv"
    ),
    features_file = purrr::map2_chr(
      dir_name,
      library_id,
      find_side_file,
      suffix = "features.tsv"
    )
  ) %>%
  left_join(sample_meta, by = "GSM") %>%
  filter(!is.na(pair)) %>%
  arrange(
    as.numeric(str_remove(pair, "pair_")),
    progression,
    GSM,
    batch
  )

nrow(library_table)
head(library_table, 10)

library_table %>%
  select(library_id, GSM, SF, pair, progression, batch, matrix_file, barcodes_file, features_file) %>%
  print(n = 20)

bad_libraries <- library_table %>%
  filter(
    is.na(matrix_file) |
      is.na(barcodes_file) |
      is.na(features_file) |
      !file.exists(matrix_file) |
      !file.exists(barcodes_file) |
      !file.exists(features_file)
  )

bad_libraries %>%
  select(library_id, matrix_file, barcodes_file, features_file) %>%
  print(n = Inf)




# 3. 检查 library_table 是否完整、是否有异常
# =========================

cat("sample_meta 生物学样本数:", nrow(sample_meta), "\n")
cat("library_table library 数:", nrow(library_table), "\n")
cat("library_table 覆盖的 GSM 数:", n_distinct(library_table$GSM), "\n")
cat("library_table 覆盖的 sample_uid 数:", n_distinct(library_table$sample_uid), "\n")

# 1) sample_meta 里有，但 matrix 文件里没找到的样本
missing_samples <- sample_meta %>%
  anti_join(
    library_table %>% distinct(GSM),
    by = "GSM"
  )

cat("missing_samples 数量:", nrow(missing_samples), "\n")
missing_samples %>% print(n = Inf)

# 看一下当前 count 来自哪个包
find("count")

# 2) 一个生物学样本对应几个 library
library_per_sample <- library_table %>%
  dplyr::count(
    pair,
    progression,
    GSM,
    SF,
    sample_uid,
    name = "n_libraries"
  ) %>%
  dplyr::arrange(desc(n_libraries), pair, progression)

library_per_sample %>% print(n = Inf)

# 3) 有多个 library/batch 的样本
multi_library_samples <- library_per_sample %>%
  dplyr::filter(n_libraries > 1)

cat("multi_library_samples 数量:", nrow(multi_library_samples), "\n")
multi_library_samples %>% print(n = Inf)

# 4) 检查文件名里的 SF 和 sample_meta 里的 SF 是否一致
sf_mismatch <- library_table %>%
  dplyr::filter(!is.na(SF_from_file), SF_from_file != SF) %>%
  dplyr::select(library_id, GSM, SF_from_file, SF, pair, progression)

cat("SF mismatch 数量:", nrow(sf_mismatch), "\n")
sf_mismatch %>% print(n = Inf)

# 5) 检查 library_id 是否重复
dup_library_id <- library_table %>%
  dplyr::count(library_id, name = "n") %>%
  dplyr::filter(n > 1)

cat("重复 library_id 数量:", nrow(dup_library_id), "\n")
dup_library_id %>% print(n = Inf)

# 保存 library 映射表
readr::write_csv(
  library_table,
  file.path(out_dir, "GSE174554_30paired_snRNA_library_table.csv")
)


#4. 读取每个 library，创建 Seurat 对象
# =========================
# pair_33 对应的原始 Matrix Market 文件在重新下载并校验后仍无法被 ReadMtx 正常读取。
# 为避免正式复现流程先在该 library 处中断，最终分析从这里直接排除 pair_33。

#重新下载并覆盖原文件后依然报错，因此排除掉第33对
# =========================
# 排除无法读取的 pair_33
# =========================

library_table_use <- library_table %>%
  dplyr::filter(pair != "pair_33")

sample_meta_use <- sample_meta %>%
  dplyr::filter(pair != "pair_33")

cat("原始 library 数:", nrow(library_table), "\n")
cat("保留 library 数:", nrow(library_table_use), "\n")

cat("原始 sample 数:", dplyr::n_distinct(library_table$sample_uid), "\n")
cat("保留 sample 数:", dplyr::n_distinct(library_table_use$sample_uid), "\n")

cat("原始 pair 数:", dplyr::n_distinct(library_table$pair), "\n")
cat("保留 pair 数:", dplyr::n_distinct(library_table_use$pair), "\n")


pair_check_use <- library_table_use %>%
  dplyr::distinct(pair, progression, sample_uid) %>%
  dplyr::count(pair, progression) %>%
  tidyr::pivot_wider(
    names_from = progression,
    values_from = n,
    values_fill = 0
  ) %>%
  dplyr::arrange(as.numeric(stringr::str_remove(pair, "pair_")))

pair_check_use %>% print(n = Inf)

pair_check_use %>%
  dplyr::filter(Primary < 1 | Recurrent < 1) %>%
  print(n = Inf)


# 读取一个 library，使用排除 pair_33 后的 library_table_use
# =========================

read_one_library_use <- function(i) {
  x <- library_table_use[i, ]
  
  message("Reading library ", i, "/", nrow(library_table_use), ": ", x$library_id)
  
  counts <- ReadMtx(
    mtx = x$matrix_file,
    cells = x$barcodes_file,
    features = x$features_file,
    feature.column = 1,
    unique.features = TRUE
  )
  
  # 防止不同 library 之间 barcode 重名
  colnames(counts) <- paste(x$library_id, colnames(counts), sep = "__")
  
  obj <- CreateSeuratObject(
    counts = counts,
    project = x$library_id,
    min.cells = 3,
    min.features = 200
  )
  
  obj$library_id <- x$library_id
  obj$GSM <- x$GSM
  obj$SF <- x$SF
  obj$pair <- x$pair
  obj$progression <- as.character(x$progression)
  obj$sample_uid <- x$sample_uid
  obj$progression_rep <- x$progression_rep
  obj$n_primary <- x$n_primary
  obj$n_recurrent <- x$n_recurrent
  obj$multi_recurrent <- x$multi_recurrent
  obj$batch <- x$batch
  obj$orig.ident <- x$library_id
  
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  
  return(obj)
}


# checkpoint 读取：每个 library 单独保存
# =========================

library_rds_dir <- file.path(out_dir, "library_level_rds_exclude_pair33")
dir.create(library_rds_dir, showWarnings = FALSE, recursive = TRUE)

failed_libraries <- list()

for (i in seq_len(nrow(library_table_use))) {
  x <- library_table_use[i, ]
  
  rds_file <- file.path(
    library_rds_dir,
    paste0(x$library_id, ".rds")
  )
  
  if (file.exists(rds_file)) {
    message("Already exists, skipping: ", x$library_id)
    next
  }
  
  message("Reading and saving ", i, "/", nrow(library_table_use), ": ", x$library_id)
  
  tryCatch(
    {
      obj <- read_one_library_use(i)
      saveRDS(obj, rds_file)
      rm(obj)
      gc()
    },
    error = function(e) {
      message("FAILED: ", x$library_id)
      message(conditionMessage(e))
      
      failed_libraries[[length(failed_libraries) + 1]] <<- tibble::tibble(
        index = i,
        library_id = x$library_id,
        GSM = x$GSM,
        SF = x$SF,
        pair = x$pair,
        progression = as.character(x$progression),
        error = conditionMessage(e)
      )
    }
  )
}

failed_libraries_df <- dplyr::bind_rows(failed_libraries)

failed_libraries_df %>% print(n = Inf)

readr::write_csv(
  failed_libraries_df,
  file.path(out_dir, "GSE174554_29paired_snRNA_failed_libraries.csv")
)

rds_files_use <- file.path(
  library_rds_dir,
  paste0(library_table_use$library_id, ".rds")
)



missing_rds <- rds_files_use[!file.exists(rds_files_use)]

cat("应有 RDS 数:", length(rds_files_use), "\n")
cat("缺失 RDS 数:", length(missing_rds), "\n")

missing_rds
seurat_list <- purrr::map(rds_files_use, readRDS)
names(seurat_list) <- library_table_use$library_id

length(seurat_list)
names(seurat_list)[1:5]

saveRDS(
  seurat_list,
  file.path(out_dir, "GSE174554_29paired_snRNA_library_level_Seurat_list_raw.rds")
)

library_cell_summary <- tibble::tibble(
  library_id = names(seurat_list),
  n_cells = purrr::map_int(seurat_list, ncol),
  n_genes = purrr::map_int(seurat_list, nrow)
) %>%
  dplyr::left_join(
    library_table_use %>%
      dplyr::select(library_id, pair, progression, sample_uid, batch),
    by = "library_id"
  ) %>%
  dplyr::arrange(n_cells)

library_cell_summary %>% print(n = Inf)

readr::write_csv(
  library_cell_summary,
  file.path(out_dir, "GSE174554_29paired_snRNA_library_cell_summary_raw.csv")
)


# 根据 library-level cell number 选择保留的 library
# 建议规则：保留 n_cells >= 100
# =========================

drop_libraries_low_cells <- library_cell_summary %>%
  dplyr::filter(n_cells < 100) %>%
  dplyr::pull(library_id)

drop_libraries_low_cells

library_table_final <- library_table_use %>%
  dplyr::filter(!library_id %in% drop_libraries_low_cells)

cat("保留 library 数:", nrow(library_table_final), "\n")
cat("保留 sample 数:", dplyr::n_distinct(library_table_final$sample_uid), "\n")
cat("保留 pair 数:", dplyr::n_distinct(library_table_final$pair), "\n")

readr::write_csv(
  library_table_final,
  file.path(out_dir, "GSE174554_29paired_snRNA_library_table_final_keep_ncells_ge100.csv")
)

rds_files_final <- file.path(
  library_rds_dir,
  paste0(library_table_final$library_id, ".rds")
)

missing_rds_final <- rds_files_final[!file.exists(rds_files_final)]

cat("缺失 RDS 数:", length(missing_rds_final), "\n")
missing_rds_final

seurat_list_final <- purrr::map(rds_files_final, readRDS)
names(seurat_list_final) <- library_table_final$library_id

length(seurat_list_final)


saveRDS(
  seurat_list_final,
  file.path(out_dir, "GSE174554_29paired_snRNA_library_level_Seurat_list_final_ncells_ge100.rds")
)



gse174554 <- merge(
  x = seurat_list_final[[1]],
  y = seurat_list_final[-1],
  project = "GSE174554_29paired_snRNA"
)

gse174554$progression <- factor(
  gse174554$progression,
  levels = c("Primary", "Recurrent")
)

gse174554$pair <- factor(gse174554$pair)
gse174554$sample_uid <- factor(gse174554$sample_uid)
gse174554$library_id <- factor(gse174554$library_id)
gse174554$batch <- factor(gse174554$batch)

gse174554

saveRDS(
  gse174554,
  file.path(out_dir, "GSE174554_29paired_snRNA_merged_raw_final_ncells_ge100.rds")
)



library_table_final %>%
  dplyr::filter(batch == "batch2") %>%
  dplyr::select(
    library_id,
    pair,
    progression,
    sample_uid,
    batch
  ) %>%
  print(n = Inf)
library_table_final %>%
  dplyr::count(
    pair,
    progression,
    sample_uid,
    name = "n_libraries"
  ) %>%
  dplyr::filter(n_libraries > 1) %>%
  dplyr::arrange(pair, progression) %>%
  print(n = Inf)




# 1. 检查关键 metadata 是否完整
# =========================

required_meta_cols <- c(
  "GSM",
  "SF",
  "pair",
  "progression",
  "sample_uid",
  "library_id",
  "batch",
  "nCount_RNA",
  "nFeature_RNA",
  "percent.mt"
)

setdiff(required_meta_cols, colnames(gse174554@meta.data))

gse174554@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    n_pairs = dplyr::n_distinct(pair),
    n_samples = dplyr::n_distinct(sample_uid),
    n_libraries = dplyr::n_distinct(library_id),
    n_primary_cells = sum(progression == "Primary"),
    n_recurrent_cells = sum(progression == "Recurrent")
  )

#2. 生成最终 sample-level metadata
# =========================

sample_table_final <- gse174554@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::distinct(pair, progression, sample_uid, GSM, SF) %>%
  dplyr::mutate(
    pair_num = as.numeric(stringr::str_remove(as.character(pair), "pair_"))
  ) %>%
  dplyr::arrange(pair_num, progression, sample_uid) %>%
  dplyr::group_by(pair, progression) %>%
  dplyr::mutate(
    progression_rep_final = dplyr::row_number()
  ) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(pair) %>%
  dplyr::mutate(
    n_primary_final = sum(progression == "Primary"),
    n_recurrent_final = sum(progression == "Recurrent"),
    multi_recurrent_final = n_recurrent_final > 1
  ) %>%
  dplyr::ungroup()

sample_table_final %>% print(n = Inf)

readr::write_csv(
  sample_table_final,
  file.path(out_dir, "GSE174554_29paired_snRNA_final_sample_table.csv")
)

#3. 把最终 sample-level 信息写回 Seurat metadata
# =========================

idx <- match(
  as.character(gse174554$sample_uid),
  sample_table_final$sample_uid
)

gse174554$progression_rep_final <- sample_table_final$progression_rep_final[idx]
gse174554$n_primary_final <- sample_table_final$n_primary_final[idx]
gse174554$n_recurrent_final <- sample_table_final$n_recurrent_final[idx]
gse174554$multi_recurrent_final <- sample_table_final$multi_recurrent_final[idx]

# GEO pair ID，避免以后和原文献 pair 编号混淆
gse174554$geo_pair <- gse174554$pair

# pair + progression 是后续配对分析时非常重要的单位
# 对 pair_11 / pair_39 这种两个 Recurrent 的情况，
# 后续可以按 pair_progression 合并为一个 Recurrent 单位
gse174554$pair_progression <- paste(
  gse174554$pair,
  gse174554$progression,
  sep = "_"
)
# sample + progression，主要方便检查
gse174554$sample_progression <- paste(
  gse174554$sample_uid,
  gse174554$progression,
  sep = "_"
)

# 设置默认身份，后面画 QC 图方便
Idents(gse174554) <- "progression"

# 4. 添加 library/sample 细胞数到每个细胞
# =========================

library_ncells <- gse174554@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::count(library_id, name = "library_n_cells_final")

sample_ncells <- gse174554@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::count(sample_uid, name = "sample_n_cells_final")

sample_nlibraries <- gse174554@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::distinct(sample_uid, library_id) %>%
  dplyr::count(sample_uid, name = "sample_n_libraries_final") %>%
  dplyr::mutate(
    multi_library_sample_final = sample_n_libraries_final > 1
  )

idx_lib <- match(
  as.character(gse174554$library_id),
  as.character(library_ncells$library_id)
)

idx_sample <- match(
  as.character(gse174554$sample_uid),
  as.character(sample_ncells$sample_uid)
)
idx_sample_lib <- match(
  as.character(gse174554$sample_uid),
  as.character(sample_nlibraries$sample_uid)
)

gse174554$library_n_cells_final <- library_ncells$library_n_cells_final[idx_lib]
gse174554$sample_n_cells_final <- sample_ncells$sample_n_cells_final[idx_sample]
gse174554$sample_n_libraries_final <- sample_nlibraries$sample_n_libraries_final[idx_sample_lib]
gse174554$multi_library_sample_final <- sample_nlibraries$multi_library_sample_final[idx_sample_lib]

gse174554@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    n_features = nrow(gse174554),
    n_pairs = dplyr::n_distinct(pair),
    n_samples = dplyr::n_distinct(sample_uid),
    n_libraries = dplyr::n_distinct(library_id),
    n_pair_progression_units = dplyr::n_distinct(pair_progression),
    n_multi_recurrent_cells = sum(multi_recurrent_final),
    n_multi_library_cells = sum(multi_library_sample_final)
  )

# 检查每个 pair 是否仍然至少有一个 Primary 和一个 Recurrent
pair_check_final <- gse174554@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::distinct(pair, progression, sample_uid) %>%
  dplyr::count(pair, progression) %>%
  tidyr::pivot_wider(
    names_from = progression,
    values_from = n,
    values_fill = 0
  ) %>%
  dplyr::arrange(as.numeric(stringr::str_remove(as.character(pair), "pair_")))

pair_check_final %>% print(n = Inf)
pair_check_final %>%
  dplyr::filter(Primary < 1 | Recurrent < 1) %>%
  print(n = Inf)

# 保存带完整 metadata 的 raw object
saveRDS(
  gse174554,
  file.path(out_dir, "GSE174554_29paired_snRNA_jiangweijuleiqian.rds")
)





metadata_summary <- gse174554@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    n_pairs = dplyr::n_distinct(pair),
    n_samples = dplyr::n_distinct(sample_uid),
    n_libraries = dplyr::n_distinct(library_id),
    primary_cells = sum(progression == "Primary"),
    recurrent_cells = sum(progression == "Recurrent"),
    multi_recurrent_cells = sum(multi_recurrent_final),
    multi_library_cells = sum(multi_library_sample_final)
  )

metadata_summary






















#接下来质控降维聚类
# GSE174554 29 paired GBM snRNA-seq
# 从已合并的 gse174554 对象开始：
# QC -> NormalizeData -> PCA -> UMAP -> clustering -> marker -> 初步注释
# ============================================================

library(Seurat)
library(tidyverse)
library(Matrix)
library(patchwork)

set.seed(1234)

# =========================
# 0. 输出路径
# =========================

out_dir <- "/home/sjq/GSE174554 30v30/GSE174554/GSE174554_30paired_snRNA_Seurat"

analysis_dir <- file.path(out_dir, "analysis_29paired")
fig_dir <- file.path(analysis_dir, "figures")
table_dir <- file.path(analysis_dir, "tables")
rds_dir <- file.path(analysis_dir, "rds")

dir.create(analysis_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(rds_dir, showWarnings = FALSE, recursive = TRUE)

# 确认当前对象存在
stopifnot(exists("gse174554"))
gse174554

# =========================
# 1. 检查 metadata
# =========================

required_cols <- c(
  "GSM",
  "SF",
  "pair",
  "geo_pair",
  "progression",
  "sample_uid",
  "library_id",
  "batch",
  "pair_progression",
  "multi_recurrent_final",
  "multi_library_sample_final",
  "nCount_RNA",
  "nFeature_RNA",
  "percent.mt"
)

missing_cols <- setdiff(required_cols, colnames(gse174554@meta.data))
missing_cols

if (length(missing_cols) > 0) {
  stop("下面这些 metadata 列缺失，请先补齐：", paste(missing_cols, collapse = ", "))
}

# 确认 factor 顺序
gse174554$progression <- factor(
  gse174554$progression,
  levels = c("Primary", "Recurrent")
)

gse174554$pair <- factor(gse174554$pair)
gse174554$sample_uid <- factor(gse174554$sample_uid)
gse174554$library_id <- factor(gse174554$library_id)
gse174554$batch <- factor(gse174554$batch)

# 总览
metadata_summary_before_QC <- gse174554@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    n_features = nrow(gse174554),
    n_pairs = dplyr::n_distinct(pair),
    n_samples = dplyr::n_distinct(sample_uid),
    n_libraries = dplyr::n_distinct(library_id),
    primary_cells = sum(progression == "Primary"),
    recurrent_cells = sum(progression == "Recurrent"),
    multi_recurrent_cells = sum(multi_recurrent_final),
    multi_library_cells = sum(multi_library_sample_final)
  )

metadata_summary_before_QC

readr::write_csv(
  metadata_summary_before_QC,
  file.path(table_dir, "01_metadata_summary_before_QC.csv")
)

# 每个 sample 的细胞数
cells_by_sample_before_QC <- gse174554@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::count(
    pair,
    progression,
    sample_uid,
    GSM,
    SF,
    name = "n_cells"
  ) %>%
  dplyr::arrange(
    as.numeric(stringr::str_remove(as.character(pair), "pair_")),
    progression,
    sample_uid
  )

readr::write_csv(
  cells_by_sample_before_QC,
  file.path(table_dir, "cell_counts_by_sample_before_QC.csv")
)

# 每个 library 的细胞数
cells_by_library_before_QC <- gse174554@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::count(
    pair,
    progression,
    sample_uid,
    library_id,
    batch,
    name = "n_cells"
  ) %>%
  dplyr::arrange(
    as.numeric(stringr::str_remove(as.character(pair), "pair_")),
    progression,
    sample_uid,
    batch
  )

readr::write_csv(
  cells_by_library_before_QC,
  file.path(table_dir, "03_cells_by_library_before_QC.csv")
)

# =========================
# 2. QC 分布
# =========================

qc_summary_before <- gse174554@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    min_nFeature_RNA = min(nFeature_RNA),
    q01_nFeature_RNA = quantile(nFeature_RNA, 0.01),
    q05_nFeature_RNA = quantile(nFeature_RNA, 0.05),
    median_nFeature_RNA = median(nFeature_RNA),
    q95_nFeature_RNA = quantile(nFeature_RNA, 0.95),
    q99_nFeature_RNA = quantile(nFeature_RNA, 0.99),
    q995_nFeature_RNA = quantile(nFeature_RNA, 0.995),
    max_nFeature_RNA = max(nFeature_RNA),
    min_nCount_RNA = min(nCount_RNA),
    q01_nCount_RNA = quantile(nCount_RNA, 0.01),
    median_nCount_RNA = median(nCount_RNA),
    q99_nCount_RNA = quantile(nCount_RNA, 0.99),
    q995_nCount_RNA = quantile(nCount_RNA, 0.995),
    max_nCount_RNA = max(nCount_RNA),
    min_percent_mt = min(percent.mt),
    median_percent_mt = median(percent.mt),
    q95_percent_mt = quantile(percent.mt, 0.95),
    q99_percent_mt = quantile(percent.mt, 0.99),
    max_percent_mt = max(percent.mt)
  )

qc_summary_before

readr::write_csv(
  qc_summary_before,
  file.path(table_dir, "04_QC_summary_before_cell_filter.csv")
)

# QC violin plot
p_qc_vln_progression <- VlnPlot(
  gse174554,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  group.by = "progression",
  pt.size = 0,
  ncol = 3
)

p_qc_vln_progression
ggsave(
  filename = file.path(fig_dir, "01_QC_violin_by_progression_before_filter.pdf"),
  plot = p_qc_vln_progression,
  width = 12,
  height = 5
)

p_qc_vln_batch <- VlnPlot(
  gse174554,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  group.by = "batch",
  pt.size = 0,
  ncol = 3
)
p_qc_vln_batch
ggsave(
  filename = file.path(fig_dir, "02_QC_violin_by_batch_before_filter.pdf"),
  plot = p_qc_vln_batch,
  width = 12,
  height = 5
)

# =========================
# 3. 细胞级 QC 过滤
# =========================
# 当前对象创建时已经用过 min.features = 200。
# 这里再做一层温和过滤。
# 如果你看完 QC 图后想调整阈值，只改这里即可。

min_features <- 300
max_features <- 10000
max_percent_mt <- 15

gse_qc <- subset(
  gse174554,
  subset = nFeature_RNA >= min_features &
    nFeature_RNA <= max_features &
    percent.mt <= max_percent_mt
)

gse_qc

qc_filter_summary <- tibble::tibble(
  step = c("before_cell_QC", "after_cell_QC"),
  n_cells = c(ncol(gse174554), ncol(gse_qc)),
  n_features = c(nrow(gse174554), nrow(gse_qc)),
  n_pairs = c(
    dplyr::n_distinct(gse174554$pair),
    dplyr::n_distinct(gse_qc$pair)
  ),
  n_samples = c(
    dplyr::n_distinct(gse174554$sample_uid),
    dplyr::n_distinct(gse_qc$sample_uid)
  ),
  n_libraries = c(
    dplyr::n_distinct(gse174554$library_id),
    dplyr::n_distinct(gse_qc$library_id)
  )
)

qc_filter_summary

readr::write_csv(
  qc_filter_summary,
  file.path(table_dir, "05_QC_filter_summary.csv")
)

# QC 后每个 sample 细胞数
qc_by_sample_after <- gse_qc@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::group_by(pair, progression, sample_uid, GSM, SF) %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    n_libraries = dplyr::n_distinct(library_id),
    median_nCount_RNA = median(nCount_RNA),
    median_nFeature_RNA = median(nFeature_RNA),
    median_percent_mt = median(percent.mt),
    .groups = "drop"
  ) %>%
  dplyr::arrange(n_cells)

qc_by_sample_after %>% print(n = Inf)

readr::write_csv(
  qc_by_sample_after,
  file.path(table_dir, "QC_by_sample_after_cell_filter.csv")
)







# QC 后 sample-level 过滤
# 规则：每个 biological sample 至少 100 个 QC-pass cells
# 然后保留 Primary/Recurrent 都存在的完整 pair
# ============================================================

sample_cell_cutoff <- 100

# 1. 统计每个 sample QC 后细胞数
sample_ncells_after_QC <- gse_qc@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::count(
    pair,
    progression,
    sample_uid,
    GSM,
    SF,
    name = "n_cells_after_QC"
  ) %>%
  dplyr::arrange(n_cells_after_QC)

sample_ncells_after_QC %>% print(n = Inf)

readr::write_csv(
  sample_ncells_after_QC,
  file.path(table_dir, "sample_ncells_after_QC_before_sample_filter.csv")
)

# 2. 找出低细胞数 sample
low_cell_samples <- sample_ncells_after_QC %>%
  dplyr::filter(n_cells_after_QC < sample_cell_cutoff)

low_cell_samples %>% print(n = Inf)

readr::write_csv(
  low_cell_samples,
  file.path(table_dir, "10_low_cell_samples_after_QC_lt100.csv")
)

# 3. 保留 >=100 cells 的 sample
keep_samples <- sample_ncells_after_QC %>%
  dplyr::filter(n_cells_after_QC >= sample_cell_cutoff) %>%
  dplyr::pull(sample_uid) %>%
  as.character()

cells_keep_sample <- rownames(gse_qc@meta.data)[
  as.character(gse_qc$sample_uid) %in% keep_samples
]

gse_qc_sample_ge100 <- subset(
  gse_qc,
  cells = cells_keep_sample
)

gse_qc_sample_ge100

# 4. 检查 sample >=100 后哪些 pair 仍然完整
pair_check_sample_ge100 <- gse_qc_sample_ge100@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::distinct(pair, progression, sample_uid) %>%
  dplyr::count(pair, progression) %>%
  tidyr::pivot_wider(
    names_from = progression,
    values_from = n,
    values_fill = 0
  ) %>%
  dplyr::arrange(as.numeric(stringr::str_remove(as.character(pair), "pair_")))

pair_check_sample_ge100 %>% print(n = Inf)

readr::write_csv(
  pair_check_sample_ge100,
  file.path(table_dir, "11_pair_check_after_sample_ge100_filter.csv")
)

# 5. 找出不完整 pair
incomplete_pairs_after_sample_filter <- pair_check_sample_ge100 %>%
  dplyr::filter(Primary < 1 | Recurrent < 1)

incomplete_pairs_after_sample_filter %>% print(n = Inf)

readr::write_csv(
  incomplete_pairs_after_sample_filter,
  file.path(table_dir, "12_incomplete_pairs_after_sample_ge100_filter.csv")
)

# 6. 保留完整 pair
complete_pairs_after_sample_filter <- pair_check_sample_ge100 %>%
  dplyr::filter(Primary >= 1, Recurrent >= 1) %>%
  dplyr::pull(pair) %>%
  as.character()

cells_keep_complete_pair <- rownames(gse_qc_sample_ge100@meta.data)[
  as.character(gse_qc_sample_ge100$pair) %in% complete_pairs_after_sample_filter
]

gse_qc_paired <- subset(
  gse_qc_sample_ge100,
  cells = cells_keep_complete_pair
)

gse_qc_paired









# 重新计算 sample / pair-level metadata
# ============================================================

sample_table_analysis <- gse_qc_paired@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::distinct(pair, progression, sample_uid, GSM, SF) %>%
  dplyr::mutate(
    pair_num = as.numeric(stringr::str_remove(as.character(pair), "pair_"))
  ) %>%
  dplyr::arrange(pair_num, progression, sample_uid) %>%
  dplyr::group_by(pair, progression) %>%
  dplyr::mutate(
    progression_rep_analysis = dplyr::row_number()
  ) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(pair) %>%
  dplyr::mutate(
    n_primary_analysis = sum(progression == "Primary"),
    n_recurrent_analysis = sum(progression == "Recurrent"),
    multi_recurrent_analysis = n_recurrent_analysis > 1
  ) %>%
  dplyr::ungroup()

sample_table_analysis %>% print(n = Inf)

readr::write_csv(
  sample_table_analysis,
  file.path(table_dir, "final_sample_table_after_QC_sample_ge100_complete_pairs.csv")
)

idx <- match(
  as.character(gse_qc_paired$sample_uid),
  as.character(sample_table_analysis$sample_uid)
)

gse_qc_paired$progression_rep_analysis <- sample_table_analysis$progression_rep_analysis[idx]
gse_qc_paired$n_primary_analysis <- sample_table_analysis$n_primary_analysis[idx]
gse_qc_paired$n_recurrent_analysis <- sample_table_analysis$n_recurrent_analysis[idx]
gse_qc_paired$multi_recurrent_analysis <- sample_table_analysis$multi_recurrent_analysis[idx]

gse_qc_paired$pair_progression_analysis <- paste(
  gse_qc_paired$pair,
  gse_qc_paired$progression,
  sep = "_"
)

gse_qc_paired$progression <- factor(
  gse_qc_paired$progression,
  levels = c("Primary", "Recurrent")
)

gse_qc_paired$pair <- droplevels(factor(gse_qc_paired$pair))
gse_qc_paired$sample_uid <- droplevels(factor(gse_qc_paired$sample_uid))
gse_qc_paired$library_id <- droplevels(factor(gse_qc_paired$library_id))
gse_qc_paired$batch <- droplevels(factor(gse_qc_paired$batch))

Idents(gse_qc_paired) <- "progression"



final_QC_sample_pair_summary <- gse_qc_paired@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    n_pairs = dplyr::n_distinct(pair),
    n_samples = dplyr::n_distinct(sample_uid),
    n_libraries = dplyr::n_distinct(library_id),
    primary_samples = dplyr::n_distinct(sample_uid[progression == "Primary"]),
    recurrent_samples = dplyr::n_distinct(sample_uid[progression == "Recurrent"]),
    primary_cells = sum(progression == "Primary"),
    recurrent_cells = sum(progression == "Recurrent"),
    multi_recurrent_pairs = dplyr::n_distinct(pair[multi_recurrent_analysis])
  )

final_QC_sample_pair_summary

readr::write_csv(
  final_QC_sample_pair_summary,
  file.path(table_dir, "final_QC_sample_pair_summary.csv")
)

saveRDS(
  gse_qc_paired,
  file.path(rds_dir, "GSE174554_after_cell_QC.rds")
)


# ============================================================
# End of final QC workflow
# Subsequent dimensional reduction, clustering and annotation are performed in later scripts.
# The superseded dims=30 / CopyKAT exploratory branch was removed from the submission version.
# ============================================================
