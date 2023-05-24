library(ggplot2)

PlotBasisCurves <- function(z, B, legend = FALSE) {
  df <- data.frame(x = rep(z, times = ncol(B)), y = c(B), element = rep(1:ncol(B), each = length(z)))
  
  ggplot(df, aes(x = x, y = y, color = factor(element))) +
    geom_line(show.legend = legend) +
    geom_vline(xintercept = knots_vec, lty = 2, col = "grey", linewidth = 0.4) +
    xlab("z-values") +
    ylab("B(z)") +
    labs(color = "Basis Function") +
    ggtitle(paste("Basis Functions of Degree", l)) +
    # @ Hier noch anpassen, dass wenn man weighted BF plottet, im Titel "weighted" steht
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
}

PlotSpline <- function(l,weighted_Z,z,dat) {
  
  #calculate the function
  f <- apply(weighted_Z, 1, sum)
  
  title_string <- paste0("Spline of degree: ",l," for simulated data")
  
  #plot
  plot_spline <- data.frame(x = z, y = f)
  plt1 <- ggplot(data = plot_spline, aes(x = z, y = f)) +
    geom_line(show.legend = legend) +
    xlab("z-values") +
    ylab("B(z)") +
    labs(color = "Basis Function") +
    ggtitle(paste("Spline of Degree", l)) +
    geom_line(colour = "red", linewidth = 1.2) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5)) +
    geom_point(data = dat, aes(x = x, y = y)) 
  
  return(plt1)
}
