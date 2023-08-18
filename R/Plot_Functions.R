source("./R/Helper_Functions.R")

#' PlotData
#'
#' Create a plot for the data
#'
#' @param data the data to plot 
#' @return a ggplot for the data
#' @examples
#' PlotData (cars_df)
# Create a plot for the data

PlotData <- function(z, y) {
  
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


#' PlotSpline
#'
#' Create a plot for the B- or P-Spline 
#'
#' @param f_hat spline predictions to be plotted
#' @return a plot of the B- or P-Spline 
#' @examples
#' PlotSpline (f_hat)
# Create a plot for the B- or P-Spline
PlotSpline <- function(f_hat) {
  
  penalized <- FALSE
  
  if(attributes(f_hat)$type == "P-Spline"){
    penalized <- TRUE
    lambda <- attributes(f_hat)$lambda
  }
  
  #title
  titles <- ifelse(penalized, paste("P-Spline of Degree", l, ",", m, "knots and", round(lambda, 2), "as penalty parameter"),
                    paste("B-Spline of Degree", l, "and", m, "knots"))
  
  #plot
  plot_spline <- data.frame(x = z, y = f_hat)
  plt <- ggplot() +
    geom_point(aes(x = z, y = y)) +
    geom_line(data = plot_spline, aes(x = z, y = f_hat), show.legend = legend,
              colour = ifelse(penalized, "red", "dodgerblue2"), linewidth = 1.2) +
    xlab("z") +
    ylab(expression(hat(f)*"(z)")) +
    labs(color = "Basis Function") +
    ggtitle(titles) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
  
  return(plt)
}

#@ hier noch predict function für f und f_2 implementieren (leon)

#' PlotSplineCompare
#'
#' Create a plot which compares the B- or P-Spline 
#'
#' @param l degree of the basis functions 
#' @param weighted_Z the weighted Z-Matrix
#' @param PLS_Z the penalized Z-Matrix
#' @param lambda the lambda which should be used, default calculated optimal_lambda
#' @param dat the data which needed to be estimated
#' @return a plot of the B- or P-Spline 
#' @examples
#' PlotSplineCompare (l, weighted_Z, PLS_Z, z, lambda = 23, data)
#' Create a plot which compares the B- or P-Spline 
PlotSplineCompare <- function(z, y, f_hat_B, f_hat_P) {
  
  #data for the plot
  plot_data <- data.frame(z, y, f_hat_B, f_hat_P)
  lambda <- attributes(f_hat_P)$lambda
  
  #plot
  plt <- ggplot(data = plot_data, aes(x = z, y = y)) +
    geom_point() +
    geom_line(aes(y = f_hat_B), colour = "dodgerblue2", linewidth = 1.2) +
    geom_line(aes(y = f_hat_P), colour = "red", linewidth = 1.2) +
    
    labs(subtitle = "B-Spline (blue) and P-Spline (red)") +
    labs(color = "Basis Function") +
    
    xlab("z") +
    ylab(expression(hat(f)*"(z)")) +
    ggtitle(paste0("B-Spline and P-Spline (penalty parameter = ", round(lambda, 2), ")")) +
    
    theme(plot.subtitle = element_markdown())+
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5)) +
    scale_fill_manual(values=c("dodgerblue2", "red"), 
                      name="Splines",
                      labels=c("B-Spline", "P-Spline")) +
    theme(legend.position="top", plot.subtitle = element_text(hjust = 0.5)) 

  return(plt)
}


#@ die Übergabeparameter sollten noch angepasst werden

#' PlotEstimatedRealSpline
#'
#' Create a plot which compares the estimated P-Spline and the real function which is the base for the data 
#'
#' @param data the data which should be estimated through a Spline
#' @param estimated_data the estimated Spline
#' @param real_function_data the true function which is the base for the data
#' @return a plot which compares the Spline and the true function
#' @examples
#' PlotEstimatedRealSpline (cars_df, estimated_data, real_function_data)
#' Create a plot which compares the estimated P-Spline and the real function which is the base for the data 
PlotEstimatedRealSpline <- function(data,estimated_data,real_function_data) {
  
  ggplot(data = data, aes(x = x, y = y)) +
    geom_point() +
    ggtitle("") +
    labs(subtitle = "Estimated P-Spline (red) and real underlying function (green)") +
    
    geom_line(data = estimated_data, aes (x = x, y = B_est ), colour = "red", linewidth = 1.2) +
    geom_line(data = estimated_data, aes (x = x, y = real), colour = "forestgreen" , linewidth = 1.2) +
    xlab("z-values") +
    ylab("B(z)") +
    
    theme(legend.position="top", plot.subtitle = element_text(hjust = 0.5)) 
    #annotate("text", x=max(data$x)-3, y=max(data$y) + 2, label= "--- Estimated P-Spline", colour = "red", size = 3) +
    #annotate("text", x=max(data$x)-2.5, y=max(data$y) , label= "--- Real underlying function", colour = "forestgreen", size = 3) 
  
}


