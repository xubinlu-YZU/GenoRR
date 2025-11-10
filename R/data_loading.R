#' 加载基因型矩阵
#' @keywords internal
load_X <- function() {
  write_log("加载基因型矩阵")
  if (!file.exists(CONFIG$in_X)) stop("基因型文件不存在：", CONFIG$in_X)
  dt <- data.table::fread(CONFIG$in_X, header = FALSE, na.strings = c("", "NA", "."))
  X  <- as.matrix(dt)
  if (any(is.na(X))) {
    write_log("发现缺失值，已统一替换为 -1", "WARN")
    X[is.na(X)] <- -1
  }
  write_log(sprintf("基因型矩阵维度：%d×%d", nrow(X), ncol(X)))
  return(X)
}

#' 加载育种值矩阵
#' @keywords internal
load_G_wide_real <- function(nrow_expect) {
  write_log("加载育种值矩阵（无列名，5-305天）")
  if (!file.exists(CONFIG$in_G)) stop("育种值文件不存在：", CONFIG$in_G)
  Gwide <- as.matrix(data.table::fread(CONFIG$in_G, header = FALSE))
  if (ncol(Gwide) != 301) stop("列数必须是 301（对应 5-305 天）")
  if (nrow(Gwide) != nrow_expect) stop(sprintf("G矩阵行数与X矩阵不符：%d vs %d", nrow(Gwide), nrow_expect))
  days <- 5:305
  colnames(Gwide) <- days
  write_log(sprintf("育种值矩阵维度：%d×%d，天数 %.0f-%.0f", nrow(Gwide), ncol(Gwide), min(days), max(days)))
  return(list(mat = Gwide, days = days))
}
