estimate_wide_parallel <- function(Xs, Gwide, days) {
  write_log("并行化处理 SNP 效应")
  Blist <- mclapply(days, function(d) {
    g <- Gwide[, which(colnames(Gwide) == d)]
    g[is.nan(g) | is.infinite(g)] <- 0
    Xs_num <- matrix(as.numeric(Xs), nrow = nrow(Xs))
    b <- pracma::lsqlin(Xs_num, g)
    return(data.table(SNP = paste0("SNP", 1:ncol(Xs)), Day = d, Effect = as.vector(b)))
  }, mc.cores = CONFIG$num_threads)
  result <- rbindlist(Blist)
  return(result)
}