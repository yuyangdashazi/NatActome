# 1. 加载必要包
# 注意：已改为CSV格式，不再需要 readxl 库（节省内存）
library(parallel)    # ZhangScore 内部依赖
library(jsonlite)    # 用于输出JSON格式结果

# 2. 加载ZhangScore函数（优化：优先使用内存优化版本）
# 检查是否有优化版本
if (file.exists("ZhangScore_optimized.R")) {
  source("ZhangScore_optimized.R")
  use_optimized <- TRUE
  cat("Using memory-optimized ZhangScore version\n", file = stderr())
} else if (file.exists("ZhangScore.R")) {
  source("ZhangScore.R")
  use_optimized <- FALSE
  cat("Using standard ZhangScore version\n", file = stderr())
} else {
  stop("ZhangScore.R or ZhangScore_optimized.R not found in current working directory")
}

# 3. 从命令行参数获取queryUp和queryDown
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("Usage: Rscript zhangscore_run.R <queryUp_genes> <queryDown_genes> <output_file>")
}

queryUp_str <- args[1]
queryDown_str <- args[2]
output_file <- args[3]

# 解析基因列表（空格分隔）
queryUp <- if (nchar(queryUp_str) > 0) {
  unlist(strsplit(trimws(queryUp_str), "\\s+"))
} else {
  character(0)
}

queryDown <- if (nchar(queryDown_str) > 0) {
  unlist(strsplit(trimws(queryDown_str), "\\s+"))
} else {
  character(0)
}

# 4. 读取 refMatrix（优化：使用CSV格式，大幅减少内存使用，适合7GB服务器）
ref_path <- "./data/CIGS.csv"

# 优化：使用CSV格式读取，比Excel格式节省大量内存
cat("Reading CSV data file (this may take a while for large files)...\n", file = stderr())
cat("Note: CSV format is much more memory-efficient than Excel\n", file = stderr())

# 使用 read.csv 读取CSV文件（比 read_excel 节省大量内存）
# 设置 check.names=FALSE 避免修改列名，stringsAsFactors=FALSE 避免因子转换
ref_df <- read.csv(ref_path, 
                   header = TRUE, 
                   row.names = 1,  # 第一列作为行名
                   check.names = FALSE,
                   stringsAsFactors = FALSE,
                   comment.char = "")  # 禁用注释字符以提高速度

# CSV读取时已经设置了 row.names=1，所以行名已经设置好了
# 检查行名是否唯一
gene_names <- rownames(ref_df)
if (any(duplicated(gene_names))) {
  warning("Duplicate gene names found. Using make.unique to handle duplicates.")
  gene_names <- make.unique(as.character(gene_names))
  rownames(ref_df) <- gene_names
}

# 所有列都是数值列（第一列已经是行名）
numeric_cols <- ref_df

# 优化：立即清理ref_df，释放内存
rm(ref_df)
gc(verbose = FALSE)

# 优化：批量转换，减少内存分配次数
cat("Converting to numeric matrix...\n", file = stderr())
numeric_cols[] <- lapply(numeric_cols, function(x) {
  as.numeric(as.character(x))
})

# 转换为矩阵，并确保所有值都是数值型
refMatrix <- as.matrix(numeric_cols)

# 立即清理numeric_cols
rm(numeric_cols)
gc(verbose = FALSE)

# 检查矩阵中是否有NA或非数值
if (any(is.na(refMatrix))) {
  warning("Matrix contains NA values. Replacing with 0.")
  refMatrix[is.na(refMatrix)] <- 0
}

# 确保矩阵是数值型
storage.mode(refMatrix) <- "numeric"

# 清理不需要的变量
rm(gene_names)
gc(verbose = FALSE)  # 强制垃圾回收

cat(sprintf("Matrix dimensions: %d genes x %d samples\n", nrow(refMatrix), ncol(refMatrix)), file = stderr())
cat(sprintf("Matrix memory: ~%.2f MB\n", object.size(refMatrix) / 1024 / 1024), file = stderr())

# 检查：必须有行名和列名
if (is.null(rownames(refMatrix)) || is.null(colnames(refMatrix))) {
  stop("refMatrix 必须包含行名（基因）和列名（样本）！")
}

# 5. 调用 ZhangScore（优化：根据系统资源调整参数）
set.seed(1234)  # 保证可重复性

# 检测操作系统，Windows不支持mclapply的多核心
# 在Windows上必须使用mcCore = 1
if (.Platform$OS.type == "windows") {
  mcCore <- 1
  cat("Windows detected: Using single core (mclapply limitation)\n", file = stderr())
} else {
  # 优化：对于7GB内存服务器，大量样本时使用单核心
  # 多核心会创建多个进程副本，增加内存使用
  n_samples <- ncol(refMatrix)
  if (n_samples > 3000) {
    mcCore <- 1  # 大量样本时使用单核心，减少内存使用
    cat("Using single core for large dataset to reduce memory usage\n", file = stderr())
  } else {
    mcCore <- 2  # 样本数较少时可以使用多核心
    cat("Using 2 cores for parallel computation\n", file = stderr())
  }
}

# 优化：根据样本数量和可用内存动态调整 permuteNum
# 对于7GB内存的服务器，需要更保守的策略
n_samples <- ncol(refMatrix)

# 估算内存需求：每个样本需要 permuteNum 个 double (8 bytes)
# 原始版本：n_samples * permuteNum * 8 bytes
# 优化版本：只使用 n_samples * 8 bytes (计数器)
# 但还需要考虑 refList 和其他临时对象的内存

# 保守估计：对于7GB内存，更严格地限制 permuteNum
# 考虑 refList 内存占用：n_samples × n_genes × 8 bytes ≈ 246 MB (9044 × 3407 × 8)
# 加上 refMatrix: 246 MB
# 加上其他临时对象，总内存需求约 500-800 MB
# 为了安全，进一步降低 permuteNum

if (n_samples > 8000) {
  # 超大数据集：使用较少的置换次数
  permuteNum <- 5000
  cat(sprintf("Very large dataset (%d samples): Using permuteNum=5000 for faster computation\n", n_samples), file = stderr())
} else if (n_samples > 5000) {
  # 大数据集：使用较少的置换次数
  permuteNum <- 5000
  cat(sprintf("Large dataset (%d samples): Using permuteNum=5000 for faster computation\n", n_samples), file = stderr())
} else if (n_samples > 2000) {
  permuteNum <- 5000
  cat(sprintf("Medium dataset (%d samples): Using permuteNum=5000\n", n_samples), file = stderr())
} else {
  permuteNum <- 5000  # 小数据集使用相同配置
  cat(sprintf("Small dataset (%d samples): Using permuteNum=5000\n", n_samples), file = stderr())
}

# 估算内存使用
refMatrix_mem <- object.size(refMatrix) / 1024 / 1024
estimated_refList_mem <- n_samples * nrow(refMatrix) * 8 / 1024 / 1024
estimated_total_mem <- refMatrix_mem + estimated_refList_mem + 200  # 加上其他对象

cat(sprintf("Starting ZhangScore calculation:\n"), file = stderr())
cat(sprintf("  Samples: %d\n", n_samples), file = stderr())
cat(sprintf("  Genes: %d\n", nrow(refMatrix)), file = stderr())
cat(sprintf("  permuteNum: %d\n", permuteNum), file = stderr())
cat(sprintf("  mcCore: %d\n", mcCore), file = stderr())
cat(sprintf("  Estimated memory: ~%.1f MB (refMatrix: %.1f MB, refList: ~%.1f MB)\n", 
            estimated_total_mem, refMatrix_mem, estimated_refList_mem), file = stderr())

# 内存警告
if (estimated_total_mem > 1000) {
  cat(sprintf("  WARNING: Estimated memory usage (%.1f MB) is high for 7GB server!\n", estimated_total_mem), file = stderr())
  cat(sprintf("  Consider further reducing permuteNum if memory issues occur.\n"), file = stderr())
}

# 强制垃圾回收，释放可能存在的临时对象
gc(verbose = FALSE)
cat("Memory cleaned before ZhangScore call\n", file = stderr())

# 根据是否使用优化版本选择函数
if (use_optimized) {
  # 使用内存优化版本，分批处理置换
  # 对于7GB内存服务器，使用更小的批次大小以减少峰值内存
  # batchSize 越小，内存峰值越低，但可能稍慢
  if (n_samples > 8000) {
    batchSize <- 200   # 超大数据集：很小的批次
  } else if (n_samples > 5000) {
    batchSize <- 500   # 大数据集：小批次
  } else {
    batchSize <- 700   # 中小数据集：中等批次
  }
  
  cat(sprintf("Using optimized version with batchSize=%d\n", batchSize), file = stderr())
  cat("Calling ZhangScore_optimized function...\n", file = stderr())
  
  tryCatch({
    results <- ZhangScore_optimized(
      refMatrix = refMatrix,
      queryUp = queryUp,
      queryDown = queryDown,
      permuteNum = permuteNum,
      pAdjMethod = "BH",
      mcCore = mcCore,
      batchSize = batchSize
    )
    cat("ZhangScore_optimized completed successfully\n", file = stderr())
  }, error = function(e) {
    cat(sprintf("ERROR in ZhangScore_optimized: %s\n", e$message), file = stderr())
    cat(sprintf("Error class: %s\n", class(e)[1]), file = stderr())
    # 尝试输出更多调试信息
    tryCatch({
      cat(sprintf("Current memory: refMatrix ~%.1f MB\n", 
                  object.size(refMatrix) / 1024 / 1024), file = stderr())
    }, error = function(e2) {
      cat("Could not get memory info\n", file = stderr())
    })
    stop(e)
  })
} else {
  # 警告：标准版本会使用大量内存，不推荐用于7GB服务器
  cat("WARNING: Using standard version which may exceed 7GB memory limit!\n", file = stderr())
  cat("Consider using ZhangScore_optimized.R for better memory efficiency.\n", file = stderr())
  
  # 使用标准版本（不推荐）
  results <- ZhangScore(
    refMatrix = refMatrix,
    queryUp = queryUp,
    queryDown = queryDown,
    permuteNum = permuteNum,
    pAdjMethod = "BH",
    mcCore = mcCore
  )
}

# 6. 验证结果结构（在删除 refMatrix 之前，使用 n_samples）
stopifnot(is.data.frame(results))
stopifnot(ncol(results) == 3)
stopifnot(nrow(results) == n_samples)

# 优化：计算完成后立即清理大矩阵，释放内存
rm(refMatrix)
gc(verbose = FALSE)

# 7. 将结果转换为JSON格式并保存
# 添加样本名作为一列
results$sample_id <- rownames(results)
results_json <- toJSON(results, pretty = TRUE)

# 写入输出文件
write(results_json, file = output_file)

# 输出成功信息到stderr（stdout用于JSON输出）
cat("ZhangScore calculation completed successfully.\n", file = stderr())
cat(paste("Results saved to:", output_file, "\n"), file = stderr())