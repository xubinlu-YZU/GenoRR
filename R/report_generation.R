generate_report <- function(Bdt, GEBVwide) {
  write_log("生成程序运行报告")
  
  # 创建一个HTML 报告
  library(rmarkdown)
  rmarkdown::render("report_template.Rmd", output_file = "run_report.html")
  
  write_log("报告生成完成")
}