standardize <- function(X) {
  write_log("标准化基因型矩阵")
  X <- as.matrix(X)
  X[X == -1] <- 0
  X[is.nan(X) | is.infinite(X)] <- 0
  X <- scale(X)
  X[is.nan(X) | is.infinite(X)] <- 0
  write_log("标准化完成")
  return(X)
}