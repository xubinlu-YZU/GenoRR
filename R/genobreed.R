#' GenoBreed: SNP Effect Value Calculation Software
#'
#' 读取基因型与育种值 → 清洗 → 标准化 → 并行估算每日SNP效应
#' → 回算个体日龄GEBV → 输出文件与可视化。
#'
#' @param genotype_file 基因型文件路径(0/1/2)，无列头。
#' @param breeding_value_file 育种值文件路径(301列，5-305天)，无列头。
#' @param output_dir 结果输出目录，默认当前目录。
#' @param num_threads 并行线程数，默认8。
#' @param log_file 日志文件名，默认"run_log.txt"。
#'
#' @return 列表：snp_effects(data.table) 与 gebv(矩阵)。
#' @export
#'
#' @examples
#' \dontrun{
#' # 使用包内示例数据
#' genobreed_main(
#'   genotype_file      = system.file("extdata", "genotype.txt",  package = "GenoBreed"),
#'   breeding_value_file = system.file("extdata", "breeding_value_wide.txt", package = "GenoBreed"),
#'   output_dir         = "result",
#'   num_threads        = 1
#' )
#' }
genobreed_main <- function(genotype_file = "genotype.txt",
                           breeding_value_file = "breeding_value_wide.txt",
                           output_dir = "result",
                           num_threads = 8,
                           log_file = "run_log.txt") {

  ## 1. 配置 & 日志
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  CONFIG <- list(
    in_X      = genotype_file,
    in_G      = breeding_value_file,
    out_B     = file.path(output_dir, "SNP_effect_daily.txt"),
    out_GEBV  = file.path(output_dir, "GEBV_daily_wide.txt"),
    log_file  = file.path(output_dir, log_file),
    threads   = num_threads
  )

  write_log <- function(msg, type = "INFO") {
    ct <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
    ln <- sprintf("[%s] %s: %s\n", ct, type, msg)
    cat(ln)
    write(ln, file = CONFIG$log_file, append = TRUE)
  }

  ## 2. 数据加载
  load_X <- function() {
    write_log("加载基因型矩阵")
    if (!file.exists(CONFIG$in_X)) stop("基因型文件不存在：", CONFIG$in_X)

    # 调试：检查文件基本信息
    tryCatch({
      first_line <- readLines(CONFIG$in_X, n = 1)
      columns <- strsplit(trimws(first_line), "\\s+")[[1]]
      write_log(sprintf("文件第一行实际列数: %d", length(columns)))
    }, error = function(e) {
      write_log("无法读取文件第一行", "WARN")
    })

    # 使用更严格的数据读取参数
    dt <- data.table::fread(CONFIG$in_X,
                            header = FALSE,
                            na.strings = c("", "NA", "."),
                            blank.lines.skip = TRUE,
                            fill = FALSE,
                            sep = "auto")  # 自动检测分隔符

    write_log(sprintf("fread读取维度: %d×%d", nrow(dt), ncol(dt)))

    # 如果列数还是不对，手动修正
    if (ncol(dt) == 1001 && length(columns) == 1000) {
      write_log("检测到列数不一致，进行修正")
      # 检查最后一列是否都是NA
      last_col_na <- sum(is.na(dt[[ncol(dt)]]))
      if (last_col_na == nrow(dt)) {
        write_log("最后一列为空，移除最后一列")
        dt <- dt[, 1:1000, with = FALSE]
      }
    }

    X  <- as.matrix(dt)
    write_log(sprintf("最终矩阵维度: %d×%d", nrow(X), ncol(X)))

    if (any(is.na(X))) {
      write_log("发现缺失值，已统一替换为 -1", "WARN")
      X[is.na(X)] <- -1
    }

    return(X)
  }

  load_G_wide_real <- function(nrow_expect) {
    write_log("加载育种值矩阵（无列名，5-305天）")
    if (!file.exists(CONFIG$in_G)) stop("育种值文件不存在：", CONFIG$in_G)
    Gwide <- as.matrix(data.table::fread(CONFIG$in_G, header = FALSE))
    if (ncol(Gwide) != 301) stop("列数必须是 301（对应 5-305 天）")
    if (nrow(Gwide) != nrow_expect) stop(sprintf("G矩阵行数与X矩阵不符：%d vs %d", nrow(Gwide), nrow_expect))
    days <- 5:305
    colnames(Gwide) <- days
    write_log(sprintf("育种值矩阵维度：%d×%d，天数 %.0f-%.0f", nrow(Gwide), ncol(Gwide), min(days), max(days)))
    list(mat = Gwide, days = days)
  }

  ## 3. 数据清洗与标准化
  clean_data <- function(X) {
    X[is.na(X)] <- 0
    X[X < -5]   <- -5
    X[X > 5]    <- 5
    X
  }

  standardize <- function(X) {
    X <- as.matrix(X)
    X[X == -1] <- 0
    X[is.nan(X) | is.infinite(X)] <- 0
    X <- scale(X)
    X[is.nan(X) | is.infinite(X)] <- 0
    X
  }

  ## 4. SNP 效应并行估算
  estimate_wide_parallel <- function(Xs, Gwide, days, num_threads = 2) {
    write_log("并行化估算 SNP 效应")
    cl <- parallel::makeCluster(num_threads)
    on.exit(parallel::stopCluster(cl), add = TRUE)

    # 确保 Xs 是数值矩阵
    Xs_num <- as.matrix(Xs)
    mode(Xs_num) <- "numeric"

    ## 把计算所需对象全部导出（补上 Xs）
    parallel::clusterExport(cl,
                            varlist = c("Xs_num", "Gwide", "days", "write_log"),
                            envir   = environment())
    parallel::clusterEvalQ(cl, {
      library(pracma)
      library(data.table)
    })

    ## 2. 逐天计算，空天补 0
    Blist <- parallel::parLapply(cl, days, function(d) {
      tryCatch({
        cat(sprintf("计算第 %.0f 天的 SNP 效应\n", d))
        g <- Gwide[, which(colnames(Gwide) == d)]
        g[is.nan(g) | is.infinite(g)] <- 0
        b <- pracma::lsqlin(Xs_num, g)
        data.table::data.table(SNP = paste0("SNP", 1:ncol(Xs_num)), Day = d, Effect = as.vector(b))
      }, error = function(e) {
        cat(sprintf("第 %.0f 天计算失败: %s\n", d, e$message))
        data.table::data.table(SNP = character(), Day = d, Effect = numeric())
      })
    })

    result <- data.table::rbindlist(Blist)
    write_log("SNP效应估算完成")
    return(result)
  }

  ## 5. GEBV 计算
  calc_gebv_wide <- function(Xs, Bdt, days) {
    write_log("计算 GEBV（基因组育种值）")

    # 确保 Xs 是数值矩阵
    Xs_num <- as.matrix(Xs)
    mode(Xs_num) <- "numeric"

    GEBVmat <- matrix(0, nrow = nrow(Xs_num), ncol = length(days))
    colnames(GEBVmat) <- days

    # 设置行名
    if (is.null(rownames(Xs_num))) {
      rownames(GEBVmat) <- paste0("IND", 1:nrow(Xs_num))
    } else {
      rownames(GEBVmat) <- rownames(Xs_num)
    }

    # 计算所有天
    success_days <- 0
    for (i in seq_along(days)) {
      current_day <- days[i]
      day_data <- Bdt[Bdt$Day == current_day, ]

      if (nrow(day_data) == 0) {
        write_log(sprintf("警告: 第 %.0f 天没有SNP效应数据", current_day), "WARN")
        next
      }

      bd <- as.numeric(day_data$Effect)

      if (length(bd) != ncol(Xs_num)) {
        write_log(sprintf("错误: 维度不匹配 - SNP效应数量(%d) != 基因型SNP数量(%d)",
                          length(bd), ncol(Xs_num)), "ERROR")
        stop("维度不匹配")
      }

      GEBVmat[, i] <- Xs_num %*% bd
      success_days <- success_days + 1

      if (i %% 50 == 0) {
        write_log(sprintf("已完成 %d/%d 天的GEBV计算", i, length(days)))
      }
    }

    write_log(sprintf("GEBV计算完成，成功计算 %d/%d 天", success_days, length(days)))
    return(GEBVmat)
  }

  ## 6. 可视化
  plot_snp_effects <- function(Bdt, out_dir) {
    write_log("生成SNP效应曲线图")

    # 选择部分SNP进行展示（避免图形过于密集）
    snp_sample <- unique(Bdt$SNP)
    if (length(snp_sample) > 50) {
      set.seed(123)
      snp_sample <- sample(snp_sample, 50)
      write_log(sprintf("SNP数量过多，随机选择50个展示"))
    }

    # 筛选数据
    plot_data <- Bdt[Bdt$SNP %in% snp_sample, ]

    # 创建纯曲线图（去掉geom_point）
    p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = Day, y = Effect, color = SNP, group = SNP)) +
      ggplot2::geom_line(linewidth = 0.8, alpha = 0.7) +  # 只保留这一行
      ggplot2::theme_minimal() +
      ggplot2::labs(
        title = "SNP Effects across Days (Selected SNPs)",
        x = "Day",
        y = "SNP Effect",
        color = "SNP"
      ) +
      ggplot2::theme(
        legend.position = "none",  # 隐藏图例，因为SNP太多
        plot.title = ggplot2::element_text(hjust = 0.5, size = 14, face = "bold"),
        axis.title = ggplot2::element_text(size = 12),
        axis.text = ggplot2::element_text(size = 10)
      ) +
      ggplot2::scale_x_continuous(breaks = seq(5, 305, by = 50))  # 设置x轴刻度

    ggplot2::ggsave(file.path(out_dir, "snp_effects_curves.png"), plot = p,
                    width = 12, height = 8, dpi = 300)
    write_log("SNP效应曲线图已保存")
  }

  plot_gebv <- function(GEBVwide, out_dir) {
    GEBVdf <- as.data.frame(GEBVwide)
    p <- ggplot2::ggplot(GEBVdf, ggplot2::aes(x = seq_len(nrow(GEBVdf)), y = GEBVdf[, 1])) +
      ggplot2::geom_line() +
      ggplot2::theme_minimal() +
      ggplot2::labs(title = "GEBV over Individuals", x = "Individual", y = "GEBV")
    ggplot2::ggsave(file.path(out_dir, "gebv_plot.png"), plot = p)
  }

  ## 7. 模型比较
  compare_models <- function(Xs, GEBVwide) {
    write_log("比较不同模型的效果")
    model1 <- stats::lm(GEBVwide[, 1] ~ Xs)
    model2 <- stats::lm(GEBVwide[, 2] ~ Xs)
    capture.output(summary(model1), file = file.path(output_dir, "model1_summary.txt"))
    capture.output(summary(model2), file = file.path(output_dir, "model2_summary.txt"))
    write_log("模型比较完成")
  }

  ## 8. 报告（已导出 txt）
  generate_report <- function(Bdt, GEBVwide, out_dir) {
    write_log("生成程序运行报告")
    report_file <- file.path(out_dir, "genobreed_report.txt")
    sink(report_file)
    cat("=== GenoBreed 分析报告 ===\n\n")
    cat("生成时间:", as.character(Sys.time()), "\n\n")
    cat("数据概览:\n")
    cat("- 个体数量:", nrow(GEBVwide), "\n")
    cat("- SNP数量:", length(unique(Bdt$SNP)), "\n")
    cat("- 分析天数:", length(unique(Bdt$Day)), "\n")
    cat("- 天数范围:", min(Bdt$Day), "-", max(Bdt$Day), "\n\n")
    cat("SNP效应统计:\n")
    print(summary(Bdt$Effect))
    cat("\nGEBV统计（所有个体和天数）:\n")
    print(summary(as.vector(GEBVwide)))
    cat("\n文件输出:\n")
    cat("- SNP效应文件: SNP_effect_daily.txt\n")
    cat("- GEBV文件: GEBV_daily_wide.txt\n")
    cat("- SNP效应图: snp_effects.png\n")
    cat("- GEBV图: gebv_plot.png\n")
    cat("- 模型摘要: model1_summary.txt, model2_summary.txt\n")
    cat("- 日志文件:", basename(CONFIG$log_file), "\n\n")
    cat("分析完成状态: 成功\n")
    sink()
    write_log(sprintf("报告已生成: %s", report_file))
  }

  ## 9. 主流程（每步都导出文件）
  write_log("========== 程序启动 ==========")
  tryCatch({
    X  <- load_X()
    G  <- load_G_wide_real(nrow(X))
    X  <- clean_data(X)
    Xs <- standardize(X)
    Bdt <- estimate_wide_parallel(Xs, G$mat, G$days, CONFIG$threads)
    data.table::fwrite(Bdt, file = CONFIG$out_B)                                    # 1. SNP 效应
    GEBVwide <- calc_gebv_wide(Xs, Bdt, G$days)
    data.table::fwrite(as.data.frame(GEBVwide), file = CONFIG$out_GEBV)            # 3. GEBV
    plot_snp_effects(Bdt, output_dir)                                              # 4. SNP 图
    plot_gebv(GEBVwide, output_dir)                                                # 5. GEBV 图
    compare_models(Xs, GEBVwide)                                                   # 6. 模型摘要
    generate_report(Bdt, GEBVwide, output_dir)                                     # 7. 报告
    write_log("========== 程序正常结束 ==========")
    list(snp_effects = Bdt, gebv = GEBVwide)
  }, error = function(e) {
    write_log(sprintf("错误: %s", e$message), "ERROR")
    stop(e)
  })
}

