<<<<<<< HEAD
PlotData <- function(z, y, legend = FALSE) {
=======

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
PlotData <- function(data) {
  
  #knots <- CreateKnots(a, b, m, equidistant = TRUE)
>>>>>>> 81e832e69b1fd5938e2c8d32fbd1cf0fad4ac723

  ggplot() +
    geom_point(aes(x = z, y = y)) +
    xlab("z") +
    ylab("y") +
    ggtitle(paste("Data")) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
}

<<<<<<< HEAD

PlotBasisCurves <- function(Z, legend = FALSE) {

  d <- attributes(Z)$number_basis_functions
  l <- attributes(Z)$degree
  m <- attributes(Z)$knots
  z <- attributes(Z)$z
  n <- attributes(Z)$n
  knots_vec <- attributes(Z)$knots_vec
  type_plot <- attributes(Z)$transformations
  
  df <- data.frame(x = rep(z, times = d), y = c(Z), element = rep(1:d, each = n))
=======
#' PlotBasisCurves
#'
#' Create a plot for the basis functions (normal, weighted)
#'
#' @param z the z-values (x) of the data
#' @param Z the Z-matrix of the basis functions (normal or weighted Z-matrix)
#' @param m number of knots
#' @param legend binary value if the legend should be shown
#' @param type_plot type of plot which should be shown (type_plot = c("normal","weighted"))
#' @return a ggplot for the basis functions
#' @examples
#' PlotBasisCurves (data$z, Z, legend = FALSE, "normal")
# Create a plot for the basis functions (normal, weighted)
PlotBasisCurves <- function(z, Z, m, legend = FALSE, type_plot) {
  
  df <- data.frame(x = rep(z, times = ncol(B)), y = c(B), 
                   element = rep(1:ncol(B), each = length(z)))
>>>>>>> 81e832e69b1fd5938e2c8d32fbd1cf0fad4ac723
  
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

#' PlotBasisCurves
#'
#' Create a prediction
#'
#' @param weighted_penalized_Z 
#' @return a prediction of 
#' @examples
#' spline_predict (weighted_Z_matrix)
# Create a
spline_predict <- function(weighted_penalized_Z){
  f_hat <- apply(weighted_penalized_Z, 1, sum)
  return(f_hat)
}
#@ ?? was ist hier wirklich das return value??

#' PlotSpline
#'
#' Create a plot for the B- or P-Spline 
#'
#' @param f_hat y values to be plotted
#' @param penalized binary value if the P-Spline or B-Spline should be plotted, default FALSE
#' @param lambda the lambda which should be used, default calculated optimal_lambda
#' @return a plot of the B- or P-Spline 
#' @examples
#' PlotSpline (f_hat, lambda = 23)
# Create a plot for the B- or P-Spline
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
  
  return(plt1)
}

#@ hier noch predict function für f und f_2 implementieren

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
    theme(legend.position="top", plot.subtitle = element_text(hjust = 0.5)) 
    
    #annotate("text", x=max(z)-2, y=max(f), label= "---   B-Spline", colour = "dodgerblue2", size = 3.5) +
    #annotate("text", x=max(z)-2, y=max(f)-1.5, label= "---   P-Spline", colour = "red", size = 3.5)
  
  plt1
  
  return(plt1)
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


