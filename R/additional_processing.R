additional_processing <- function(X) {
  write_log("执行额外数据处理")
  
  # 增加更多的数据处理步骤
  X_smooth <- apply(X, 2, function(x) filter(x, rep(1/5, 5), sides = 2))  # 使用移动平均进行平滑
  
  write_log("额外数据处理完成")
  return(X_smooth)
}