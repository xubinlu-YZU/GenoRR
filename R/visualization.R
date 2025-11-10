plot_snp_effects <- function(Bdt) {
  library(ggplot2)
  ggplot(Bdt, aes(x = SNP, y = Effect, color = factor(Day))) +
    geom_point() +
    theme_minimal() +
    labs(title = "SNP Effects across Days", x = "SNP", y = "Effect")
  ggsave("snp_effects.png")
}

plot_gebv <- function(GEBVwide) {
  library(ggplot2)
  GEBVdf <- as.data.frame(GEBVwide)
  ggplot(GEBVdf, aes(x = 1:nrow(GEBVdf), y = GEBVdf[,1])) +
    geom_line() +
    theme_minimal() +
    labs(title = "GEBV over Individuals", x = "Individual", y = "GEBV")
  ggsave("gebv_plot.png")
}