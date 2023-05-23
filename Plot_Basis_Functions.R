library(ggplot2)

PlotBasisCurves <- function(z, B) {
  df <- data.frame(x = rep(z, times = ncol(B)), y = c(B), element = rep(1:ncol(B), each = length(z)))
  
  ggplot(df, aes(x = x, y = y, color = factor(element))) +
    geom_line() +
    xlab("z-values") +
    ylab("B(z)") +
    labs(color = "Basis Function") +
    ggtitle(paste("Basis Functions of Degree", degree)) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
}
