PlotData <- function(z, y, legend = FALSE) {

  ggplot() +
    geom_point(aes(x = z, y = y)) +
    xlab("z") +
    ylab("y") +
    ggtitle(paste("Data")) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
}


PlotBasisCurves <- function(Z, legend = FALSE) {

  d <- attributes(Z)$number_basis_functions
  l <- attributes(Z)$degree
  m <- attributes(Z)$knots
  z <- attributes(Z)$z
  n <- attributes(Z)$n
  knots_vec <- attributes(Z)$knots_vec
  type_plot <- attributes(Z)$transformations
  
  df <- data.frame(x = rep(z, times = d), y = c(Z), element = rep(1:d, each = n))
  
  ggplot(df, aes(x = x, y = y, color = factor(element))) +
    geom_line(show.legend = legend) +
    geom_vline(xintercept = knots_vec, lty = 2, col = "grey", linewidth = 0.4) +
    xlab("z") +
    ylab("B(z)") +
    labs(color = "Basis Function") +
    ggtitle(ifelse(type_plot == "none", 
                   paste("Basis Functions of Degree", l, "and", m, "knots"),
                   ifelse(type_plot == "weighted", 
                          paste("Weighted Basis Functions of Degree", l, "and", m, "knots"),
                          paste("Penalized weighted Basis Functions of Degree", l, "and", m, "knots")))) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
}

spline_predict <- function(weighted_penalized_Z){
  f_hat <- apply(weighted_penalized_Z, 1, sum)
  return(f_hat)
}

PlotSpline <- function(f_hat, penalized = FALSE, lambda = optimal_lambda) {
  
  #title
  titles <- ifelse(penalized, paste("P-Spline of Degree", l, ",", m, "knots and", round(lambda, 2), "as penalty parameter"),
                    paste("B-Spline of Degree", l, "and", m, "knots"))
  
  #plot
  plot_spline <- data.frame(x = z, y = f_hat)
  plt1 <- ggplot() +
    geom_point(aes(x = z, y = y)) +
    geom_line(data = plot_spline, aes(x = z, y = f_hat), show.legend = legend,
              colour = ifelse(penalized, "red", "dodgerblue2"), linewidth = 1.2) +
    xlab("z") +
    ylab(expression(hat(f)*"(z)")) +
    labs(color = "Basis Function") +
    ggtitle(titles) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5)) 
     #+
    #geom_line(aes(y = real), colour = "green", linewidth = 1.2) @ real function plotten
  
  return(plt1)
}

#@ hier noch predict function für f und f_2 implementieren
#@ Hier ggf. einen ggtitle, der über beide Bilder geht, sonst hat man Wiederholung mit degree und knots
PlotSplineCompare <- function(l, weighted_Z, PLS_Z, z, lambda = optimal_lambda, dat) {
  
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
    
    xlab("z") +
    ylab(expression(hat(f)*"(z)")) +
    ggtitle(paste("B-Spline of Degree", l, "and P-Spline with penalty parameter", round(lambda, 2))) +
    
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


