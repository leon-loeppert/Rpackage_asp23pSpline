PlotSplineCI <- function(z, y, f_hat, sigma) {
  
  CI <- 1.96*sigma
  
  attr_f <- attributes(f_hat)
  penalized <- ifelse(attr_f$type == "P-Spline", TRUE, FALSE)
  l <- attr_f$basis_function_info$degree
  m <- attr_f$basis_function_info$knots
  lambda <- attr_f$lambda
  
  #title
  titles <- ifelse(penalized, paste0("P-Spline (penalty parameter ", round(lambda, 2), ")"),
                   paste("B-Spline"))
  
  #plot
  plot_data <- data.frame(z = z, y = y)
  plt <- ggplot(data = plot_data, aes(x = z, y = y)) +
    geom_point()+
    geom_line(aes(x = z, y = f_hat), 
              colour = ifelse(penalized, "red", "dodgerblue2"), 
              linewidth = 1.2, 
              show.legend = legend) +
    xlab("z-values") +
    ylab(expression(hat(f)*"(z)")) +
    labs(color = "Spline") +
    ggtitle(titles) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5)) +
    geom_ribbon(aes(x = z, y = f_hat, ymin = f_hat - CI, ymax = f_hat + CI), alpha = 0.1, fill = "blue")
  
  return(plt)
}




