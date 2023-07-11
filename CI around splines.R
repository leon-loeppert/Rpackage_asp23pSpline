CI <- 1.96*sigma

PlotSplineCI <- function(l, m, weighted_Z, z, dat, lambda, penalized = FALSE, CI = CI) {
  
  #calculate the function
  f <- apply(weighted_Z, 1, sum)
  
  #title
  titles <- ifelse(penalized, paste("P-Spline of Degree", l, ",", m, "knots and", lambda, "as penalty parameter"),
                   paste("B-Spline of Degree", l, "and", m, "knots"))
  
  #plot
  plot_spline <- data.frame(x = z, y = f)
  plt1 <- ggplot(data = plot_spline, aes(x = z, y = f)) +
    geom_line(show.legend = legend) +
    xlab("z-values") +
    ylab("B(z)") +
    labs(color = "Basis Function") +
    ggtitle(titles) +
    geom_line(colour = "red", linewidth = 1.2) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5)) +
    geom_point(data = dat, aes(x = x, y = y))+
    geom_ribbon(aes(x = dat$x, y = dat$y, ymin = y - CI, ymax = y + CI), alpha = 0.1, fill = "blue")
  
  return(plt1)
}

#plot_B <- PlotSplineCI(l, m, weighted_Z, z, data, lambda, penalized = FALSE, CI)
#plot_B
#plot_P <- PlotSplineCI(l, m, PLS_Z, z, data, lambda, penalized = TRUE, CI)
#plot_P
#
#ggarrange(plot_B, plot_P, ncol = 2, nrow = 1)


