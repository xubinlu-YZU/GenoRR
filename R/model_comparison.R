compare_models <- function(Xs, GEBVwide) {
  write_log("比较不同模型的效果")
  
  # 使用线性回归模型进行比较
  model1 <- lm(GEBVwide[, 1] ~ Xs)
  model2 <- lm(GEBVwide[, 2] ~ Xs)
  
  # 输出模型的汇总信息
  summary(model1)
  summary(model2)
  
  write_log("模型比较完成")
}