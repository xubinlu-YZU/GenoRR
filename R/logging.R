write_log <- function(msg, type = "INFO") {
  log_msg <- sprintf("[%s] %s: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), type, msg)
  cat(log_msg)
  write(log_msg, file = CONFIG$log_file, append = TRUE)
}