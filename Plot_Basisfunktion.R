library(ggplot2)


plot_curves <- function(z, bmatrix, tit) {
  df <- data.frame(x = rep(z, times = ncol(bmatrix)), y = c(bmatrix), element = rep(1:ncol(bmatrix), each = length(z)))
  
  ggplot(df, aes(x = x, y = y, color = factor(element))) +
    geom_line() +
    xlab("x") +
    ylab("y") +
    labs(color = "Basis Function", title = tit) +
    theme_minimal()
}

# Example 
plot_curves(z, B0, tit="Basis Functions Degree = 0")
plot_curves(z, B1, tit="Basis Functions Degree = 1")

