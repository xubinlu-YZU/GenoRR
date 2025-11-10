estimate_wide_parallel <- function(Xs, Gwide, days) {
  write_log("并行化估算 SNP 效应")
  Blist <- parallel::mclapply(days, function(d) {
    write_log(sprintf("计算第 %.0f 天的 SNP 效应", d))
    g <- Gwide[, which(colnames(Gwide) == d)]
    g[is.nan(g) | is.infinite(g)] <- 0
    Xs_num <- matrix(as.numeric(Xs), nrow = nrow(Xs))
    b <- pracma::lsqlin(Xs_num, g)
    data.table::data.table(SNP = paste0("SNP", 1:ncol(Xs)), Day = d, Effect = as.vector(b))
  }, mc.cores = CONFIG$num_threads)
  result <- data.table::rbindlist(Blist)
  write_log("SNP效应估算完成")
  return(result)
}