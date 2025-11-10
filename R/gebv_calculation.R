calc_gebv_wide <- function(Xs, Bdt, days) {
  write_log("计算 GEBV（基因组育种值）")
  GEBVmat <- matrix(0, nrow = nrow(Xs), ncol = length(days))
  colnames(GEBVmat) <- days
  if (is.null(rownames(Xs))) rownames(GEBVmat) <- paste0("IND", 1:nrow(Xs))
  for (i in seq_along(days)) {
    bd <- Bdt[Day == days[i], Effect]
    GEBVmat[, i] <- Xs %*% bd
  }
  write_log("GEBV计算完成")
  return(GEBVmat)
}