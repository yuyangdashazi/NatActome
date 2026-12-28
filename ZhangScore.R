#' ZhangScore
#'
#' The implementation of ZhangScore
#'
#' @details `ZhangScore()` returns a data.frame, each row of which contains score,
#' pValue and adjusted-pValue for one sample in the refMatrix.
#' @references "Zhang S D et al. BMC bioinformatics, 2008, 9(1): 258".
#' @param refMatrix A matrix
#' @param queryUp,queryDown character vectors. if there is no up or down signatures,
#' you should set: queryUp = NULL or queryDown = NULL.
#' @param permuteNum number of perturbation time for computing pValue
#' @param pAdjMethod method to use for computing adjudted-pValue
#' @param mcCore the number of core to use for parallel computing
#' @importFrom parallel mclapply
#' @export
#' @examples
#' set.seed(1234)
#' ref <- matrix(rnorm(1000), nrow = 10,
#'   dimnames = list(paste0("gene", 1:10), paste0("drug", 1:100)))
#' Up <- c("gene1", "gene2")
#' Down <- c("gene9", "gene10")
#' ZhangScore(refMatrix = ref, queryUp = Up, queryDown = Down)

#######################The implementation of zhangscore#########################
ZhangScore <- function(refMatrix, queryUp, queryDown,
                                   permuteNum = 10000, pAdjMethod = "BH",
                                   mcCore = 1) {

  if (is.data.frame(refMatrix)) {refMatrix <- as.matrix(refMatrix)}

  if (is.null(colnames(refMatrix)) || is.null(rownames(refMatrix))) {
    stop("Warning: refMatrix should have both rownames and colnames!")
  }

  if (is.null(queryUp)) {queryUp <- character(0)}
  if (is.null(queryDown)) {queryDown <- character(0)}

  if (!is.character(queryUp)) {queryUp <- as.character(queryUp)}
  if (!is.character(queryDown)) {queryUp <- as.character(queryDown)}

  ## Convert the gene expression matrix to ranked list (memory optimized)
  ## 优化：不存储完整的排序向量，只存储必要的排名信息
  matrixToRankedList <- function(refMatrix) {
    n_samples <- ncol(refMatrix)
    n_genes <- nrow(refMatrix)
    
    ## Allocate memory for the refList
    refList <- vector("list", n_samples)
    
    # 优化：分批处理，避免同时创建太多临时对象
    batch_size <- min(1000, n_samples)  # 每批处理1000个样本
    
    for(batch_start in seq(1, n_samples, by = batch_size)) {
      batch_end <- min(batch_start + batch_size - 1, n_samples)
      
      for(i in batch_start:batch_end) {
        ## Sort the reference gene lists based on the absolute value
        refSort <- refMatrix[order(abs(refMatrix[, i]), decreasing=TRUE), i]
        ## Make ranks for the reference gene lists with sign
        ## if two variables are equal, their ranks will be averaged
        refRank <- rank(abs(refSort)) * sign(refSort)
        refList[[i]] <- refRank
        
        # 立即清理临时对象，释放内存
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
      ## Compute the maximal theoretical score
      maxTheoreticalScore <- sum(abs(refRank)[1:length(queryRank)] *
                                   abs(queryRank))
      ## The final score
      score <- sum(queryRank * refRank[names(queryRank)], na.rm=TRUE)/
        maxTheoreticalScore
    }
    else {
      score <- NA
    }
    return(score)
  }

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
  ## Compute the scores for each sample in the reference lists. mcCore is the
  ## number of cores to use for parallel computing. Set it based on your computer.
  score <- mclapply(refList, computeScore, queryRank = queryVector,
                    mc.cores = mcCore)
  score <- as.vector(do.call(rbind, score))
  ## Memory-optimized: Process permutations incrementally instead of storing all
  ## This avoids creating a large permuteScore matrix (n_samples x permuteNum)
  ## which can consume hundreds of MB or even GB of memory
  
  n_samples <- length(score)
  score_abs <- abs(score)
  score_abs[is.na(score_abs)] <- 0
  
  # Initialize counter instead of full matrix
  # This reduces memory from n_samples * permuteNum * 8 bytes to n_samples * 8 bytes
  pValue_count <- numeric(n_samples)
  
  # Process permutations in batches to further reduce peak memory
  # 对于7GB服务器，使用更小的批次大小以减少内存峰值
  if (n_samples > 8000) {
    batchSize <- 500  # 超大数据集：小批次
  } else if (n_samples > 5000) {
    batchSize <- 750  # 大数据集：中等批次
  } else {
    batchSize <- min(1000, permuteNum)  # 标准批次
  }
  
  n_batches <- ceiling(permuteNum / batchSize)
  
  cat(sprintf("Processing %d permutations in %d batches (batch size: %d)\n", 
              permuteNum, n_batches, batchSize), file = stderr())
  
  for (batch_idx in 1:n_batches) {
    batch_start <- (batch_idx - 1) * batchSize + 1
    batch_end <- min(batch_idx * batchSize, permuteNum)
    
    for(n in batch_start:batch_end) {
      ## Prepare the random query signatures
      bootSample <- sample(c(-1,1), replace = TRUE,
                           size = length(queryUp) + length(queryDown))
      names(bootSample) <- sample(rownames(refMatrix), replace = FALSE,
                                  size = length(queryUp) + length(queryDown))
      ## Compute the random scores for each sample in the reference lists
      bootScore <- mclapply(refList, computeScore, queryRank = bootSample,
                            mc.cores = mcCore)
      bootScore <- as.vector(do.call(rbind, bootScore))
      bootScore[is.na(bootScore)] <- 0
      
      # Increment counter directly instead of storing in matrix
      bootScore_abs <- abs(bootScore)
      comparison <- bootScore_abs >= score_abs
      pValue_count <- pValue_count + as.numeric(comparison)
      
      # 清理临时对象（关键：立即释放内存）
      rm(bootSample, bootScore, bootScore_abs, comparison)
    }
    
    # 每批处理后立即进行垃圾回收（对于大数据集更频繁）
    if (n_samples > 5000) {
      gc(verbose = FALSE)  # 大数据集：每批都回收
    } else if (batch_idx %% 5 == 0) {
      gc(verbose = FALSE)  # 小数据集：每5批回收一次
    }
    
    # 进度输出
    if (batch_idx %% 10 == 0 || batch_idx == n_batches) {
      cat(sprintf("  Progress: %d/%d batches (%.1f%%)\n", 
                  batch_idx, n_batches, batch_idx / n_batches * 100), file = stderr())
    }
  }
  
  ## Compute the p-value based on bootstrap method
  pValue <- pValue_count / permuteNum
  ## Compute the adjusted p-value. The adjusting method can be reseted
  ## (Refer to p.adjust()).
  pAdjust <- p.adjust(pValue, method = pAdjMethod)

  scoreResult <- data.frame(Score = score, pValue = pValue, pAdjValue = pAdjust)
  rownames(scoreResult) <- colnames(refMatrix)
  return(scoreResult)
}
################################################################################

