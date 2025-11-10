clean_data <- function(X) {
  write_log("清洗数据：处理缺失值和异常值")
  X[is.na(X)] <- 0
  X[X < -5] <- -5
  X[X > 5]  <- 5
  write_log("数据清洗完成")
  return(X)
}