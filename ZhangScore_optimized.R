#' ZhangScore (Memory Optimized Version)
#'
#' The implementation of ZhangScore with memory optimizations
#'
#' @details This is a memory-optimized version that processes permutations in batches
#' to reduce peak memory usage. Instead of storing all permuteScore in memory at once,
#' it processes them in chunks and accumulates p-values incrementally.
#'
#' @param refMatrix A matrix
#' @param queryUp,queryDown character vectors
#' @param permuteNum number of perturbation time for computing pValue
#' @param pAdjMethod method to use for computing adjusted-pValue
#' @param mcCore the number of core to use for parallel computing
#' @param batchSize number of permutations to process in each batch (default: 1000)
#' @importFrom parallel mclapply
#' @export

ZhangScore_optimized <- function(refMatrix, queryUp, queryDown,
                                 permuteNum = 10000, pAdjMethod = "BH",
                                 mcCore = 1, batchSize = 1000) {
  
  if (is.data.frame(refMatrix)) {refMatrix <- as.matrix(refMatrix)}
  
  if (is.null(colnames(refMatrix)) || is.null(rownames(refMatrix))) {
    stop("Warning: refMatrix should have both rownames and colnames!")
  }
  
  if (is.null(queryUp)) {queryUp <- character(0)}
  if (is.null(queryDown)) {queryDown <- character(0)}
  
  if (!is.character(queryUp)) {queryUp <- as.character(queryUp)}
  if (!is.character(queryDown)) {queryDown <- as.character(queryDown)}
  
  ## Convert the gene expression matrix to ranked list (memory optimized)
  matrixToRankedList <- function(refMatrix) {
    n_samples <- ncol(refMatrix)
    n_genes <- nrow(refMatrix)
    refList <- vector("list", n_samples)
    
    # 优化：分批处理，避免同时创建太多临时对象
    # 对于超大数据集，使用更小的批次以减少峰值内存
    if (n_samples > 8000) {
      batch_size <- 500  # 超大数据集：很小的批次
    } else if (n_samples > 5000) {
      batch_size <- 750  # 大数据集：小批次
    } else {
      batch_size <- min(1000, n_samples)  # 标准批次
    }
    
    cat(sprintf("Creating refList in batches of %d samples\n", batch_size), file = stderr())
    
    for(batch_start in seq(1, n_samples, by = batch_size)) {
      batch_end <- min(batch_start + batch_size - 1, n_samples)
      
      for(i in batch_start:batch_end) {
        refSort <- refMatrix[order(abs(refMatrix[, i]), decreasing=TRUE), i]
        refRank <- rank(abs(refSort)) * sign(refSort)
        refList[[i]] <- refRank
        # 立即清理临时对象
        rm(refSort, refRank)
      }
      
      # 每批处理后立即进行垃圾回收（对于大数据集更频繁）
      if (n_samples > 5000) {
        gc(verbose = FALSE)  # 大数据集：每批都回收
      } else if (batch_end %% 2000 == 0) {
        gc(verbose = FALSE)  # 小数据集：每2000个样本回收一次
      }
      
      # 进度输出
      if (batch_end %% 2000 == 0 || batch_end == n_samples) {
        cat(sprintf("  Progress: %d/%d samples processed (%.1f%%)\n", 
                    batch_end, n_samples, batch_end / n_samples * 100), file = stderr())
      }
    }
    
    return(refList)
  }
  
  ## The core part for computing the zhangscore
  computeScore <- function(refRank, queryRank) {
    if(length(intersect(names(refRank), names(queryRank))) > 0) {
      maxTheoreticalScore <- sum(abs(refRank)[1:length(queryRank)] *
                                   abs(queryRank))
      score <- sum(queryRank * refRank[names(queryRank)], na.rm=TRUE)/
        maxTheoreticalScore
    }
    else {
      score <- NA
    }
    return(score)
  }
  
  ## Save column names early to avoid any potential scoping issues
  sample_names <- colnames(refMatrix)
  gene_names <- rownames(refMatrix)
  
  ## Prepare the ranked reference lists (memory optimized)
  cat("Creating ranked reference lists (this may take a while)...\n", file = stderr())
  cat(sprintf("Memory before refList creation: refMatrix ~%.1f MB\n", 
              object.size(refMatrix) / 1024 / 1024), file = stderr())
  
  # 分批创建 refList，每批处理后立即进行垃圾回收
  refList <- tryCatch({
    matrixToRankedList(refMatrix)
  }, error = function(e) {
    cat(sprintf("ERROR creating refList: %s\n", e$message), file = stderr())
    cat(sprintf("Memory status: refMatrix ~%.1f MB\n", 
                object.size(refMatrix) / 1024 / 1024), file = stderr())
    stop(e)
  })
  
  cat(sprintf("Memory after refList creation: refList ~%.1f MB\n", 
              object.size(refList) / 1024 / 1024), file = stderr())
  
  # 强制垃圾回收
  gc(verbose = FALSE)
  
  ## Prepare the query signatures
  queryVector <- c(rep(1, length(queryUp)), rep(-1, length(queryDown)))
  names(queryVector) <- c(queryUp, queryDown)
  
  ## Compute the scores for each sample
  score <- mclapply(refList, computeScore, queryRank = queryVector,
                    mc.cores = mcCore)
  score <- as.vector(do.call(rbind, score))
  
  # Handle NA values in score (set to 0 for comparison purposes)
  score_abs <- abs(score)
  score_abs[is.na(score_abs)] <- 0
  
  ## Memory optimization: Process permutations in batches
  ## Instead of storing all permuteScore, we accumulate p-values incrementally
  n_samples <- length(score)
  
  # Initialize counters for p-value calculation
  # For each sample, count how many permutations have |permuteScore| >= |score|
  pValue_count <- numeric(n_samples)  # Use numeric instead of integer for better precision
  
  # Process permutations in batches
  n_batches <- ceiling(permuteNum / batchSize)
  
  for (batch_idx in 1:n_batches) {
    # Determine how many permutations in this batch
    batch_start <- (batch_idx - 1) * batchSize + 1
    batch_end <- min(batch_idx * batchSize, permuteNum)
    batch_size <- batch_end - batch_start + 1
    
    # Process this batch of permutations
    for(n in batch_start:batch_end) {
      ## Prepare the random query signatures
      bootSample <- sample(c(-1,1), replace = TRUE,
                           size = length(queryUp) + length(queryDown))
      names(bootSample) <- sample(gene_names, replace = FALSE,
                                  size = length(queryUp) + length(queryDown))
      
      ## Compute the random scores for each sample
      bootScore <- mclapply(refList, computeScore, queryRank = bootSample,
                            mc.cores = mcCore)
      bootScore <- as.vector(do.call(rbind, bootScore))
      bootScore[is.na(bootScore)] <- 0
      
      # Increment counters for samples where |bootScore| >= |score|
      # Convert logical comparison to numeric (TRUE=1, FALSE=0)
      bootScore_abs <- abs(bootScore)
      comparison <- bootScore_abs >= score_abs
      pValue_count <- pValue_count + as.numeric(comparison)
    }
    
    # Optional: garbage collection after each batch
    if (batch_idx %% 10 == 0) {
      gc(verbose = FALSE)
    }
  }
  
  ## Compute the p-value based on bootstrap method
  pValue <- pValue_count / permuteNum
  
  # Ensure pValue is valid (between 0 and 1)
  pValue[pValue < 0] <- 0
  pValue[pValue > 1] <- 1
  
  ## Compute the adjusted p-value
  pAdjust <- p.adjust(pValue, method = pAdjMethod)
  
  scoreResult <- data.frame(Score = score, pValue = pValue, pAdjValue = pAdjust)
  rownames(scoreResult) <- sample_names
  
  # Clean up
  rm(refList, pValue_count, score_abs)
  gc(verbose = FALSE)
  
  return(scoreResult)
}

