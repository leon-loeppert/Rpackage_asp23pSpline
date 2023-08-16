PlotData <- function(data, legend = FALSE) {
  
  knots <- CreateKnots(a, b, m, equidistant = TRUE)

  ggplot(data, aes(x = x, y = y)) +
    geom_point() +
    geom_vline(xintercept = knots, lty = 2, col = "blue", linewidth = 0.4, alpha = 0.3) +
    xlab("z-values") +
    ylab("B(z)") +
    #labs(color = "Basis Function") +
    ggtitle(paste("Data to approximate by splines")) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
}


PlotBasisCurves <- function(z, B, m, legend = FALSE, type_plot) {
  df <- data.frame(x = rep(z, times = ncol(B)), y = c(B), element = rep(1:ncol(B), each = length(z)))
  
  ggplot(df, aes(x = x, y = y, color = factor(element))) +
    geom_line(show.legend = legend) +
    geom_vline(xintercept = knots_vec, lty = 2, col = "grey", linewidth = 0.4) +
    xlab("z-values") +
    ylab("B(z)") +
    labs(color = "Basis Function") +
    ggtitle(ifelse(type_plot == "normal", 
                   paste("Basis Functions of Degree", l, "and", m, "knots"),
                   ifelse(type_plot == "weighted", 
                          paste("Weighted Basis Functions of Degree", l, "and", m, "knots"),
                          paste("Penalized Basis Functions of Degree", l, "and", m, "knots")))) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
}

spline_predict <- function(weighted_penalized_Z){
  f_hat <- apply(weighted_penalized_Z, 1, sum)
  return(f_hat)
}

PlotSpline <- function(f_hat, penalized = FALSE, lambda) {
  
  #title
  titles <- ifelse(penalized, paste("P-Spline of Degree", l, ",", m, "knots and", round(lambda, 4), "as penalty parameter"),
                    paste("B-Spline of Degree", l, "and", m, "knots"))
  
  #plot
  plot_spline <- data.frame(x = z, y = f_hat)
  plt1 <- ggplot() +
    geom_point(aes(x = z, y = y)) +
    geom_line(data = plot_spline, aes(x = z, y = f_hat), show.legend = legend,
              colour = ifelse(penalized, "dodgerblue2", "red"), linewidth = 1.2) +
    xlab("z-values") +
    ylab(expression(hat(f))) +
    labs(color = "Basis Function") +
    ggtitle(titles) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5)) 
     #+
    #geom_line(aes(y = real), colour = "green", linewidth = 1.2) @ real function plotten
  
  return(plt1)
}


PlotSplineCompare <- function(l,weighted_Z, PLS_Z, z, lambda,dat) {
  
  #calculate the function
  f <- apply(weighted_Z, 1, sum)
  f_2 <- apply(PLS_Z, 1, sum)
  
  
  #data for the plot
  plot_spline <- data.frame(x = z, y = f)
  plot_penalized <- data.frame(x = z, y = f_2)
  
  #plot
  plt1 <- ggplot(data = dat, aes(x = x, y = y)) +
    geom_point() +
    geom_line(data = plot_spline, aes(x = z, y = f), colour = "dodgerblue2", linewidth = 1.2, alpha = 0.92) +
    geom_line(data = plot_penalized, aes(x = x, y = y), colour = "red", linewidth = 1.2) +
    
    labs(subtitle = "B-Spline (blue) and P-Spline (red)") +
    labs(color = "Basis Function") +
    
    xlab("z-values") +
    ylab("B(z)") +
    ggtitle(paste("B-Spline of Degree", l, "and P-Spline with penalty parameter", round(lambda, 4)) +
    
    theme(plot.subtitle = element_markdown())+
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5)) +
    scale_fill_manual(values=c("dodgerblue2", "red"), 
                      name="Splines",
                      labels=c("B-Spline", "P-Spline")) +
    theme(legend.position="top", plot.subtitle = element_text(hjust = 0.5)) +
    
    annotate("text", x=max(z)-2, y=max(f), label= "---   B-Spline", colour = "dodgerblue2", size = 3.5) +
    annotate("text", x=max(z)-2, y=max(f)-1.5, label= "---   P-Spline", colour = "red", size = 3.5)
  
  plt1
  
  return(plt1)
}


