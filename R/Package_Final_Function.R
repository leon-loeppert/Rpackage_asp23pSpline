# function which combines everything


Spline <- function(data) {
  
  z <- data$x 
  
  # Set parameters: ----
  a <- min(z) # left border; recommended to set min(z)
  b <- max(z) # right border; recommended to set max(z)
  m <- 40 # number of knots 
  l <- 3 # degree of the Basis Functions
  d <- m + l - 1
  
  
  # Plot data: ----
  #PlotData(data)
  
  
  ##################
  # Basis functions
  ##################
  
  # Creation of basis matrix: ----
  Z <- CreateBasis(z, a, b, m, l)
  #Z
  
  # Visualization of basis functions: ----
  #PlotBasisCurves(z, Z, m, legend = FALSE, "normal")
  
  # Creation of weighted basis matrix: ----
  #weighted_Z <- CreateWeightedPenalizedBasis(Z, data$y)
  
  # Visualization of weighted basis functions: ----
  #PlotBasisCurves(z, weighted_Z, m, legend = FALSE, "weighted")
  
  
  #############
  # B-splines
  #############
  
  # Visualization of B-splines: ----
  #plot_B <- PlotSpline(l, m, weighted_Z, z, data, lambda, penalized = FALSE)
  #plot_B
  
  
  #############
  # P-splines
  #############
  
  # Creation penalized weighted basis matrix: ----
  lambda <- 100
  PLS_Z <- CreateWeightedPenalizedBasis(Z, data$y, lambda)
  
  # Visualization of penalized weighted basis functions: ----
  #PlotBasisCurves(z, PLS_Z, m, legend = FALSE, "penalized")
  
  # Visualization of  P-spline: -----
  #plot_P <- PlotSpline(l, m, PLS_Z, z, data, lambda, penalized = TRUE)
  #plot_P
  
  # Comparison of B- and P-spline: -----
  #ggarrange(plot_B, plot_P, ncol = 2, nrow = 1)
  #PlotSplineCompare(l, weighted_Z, PLS_Z, z, lambda,data)

  return_object <- list(a,b,PLS_Z)
  names(return_object) <- c("left_border", "right_border", "penalized_ZMatrix")
  
  return(return_object)
  
  
    
}

summary <- function(obj){
  cat( 
    "left interval border: ", obj$left_border, "\n",
    "right interval border: ", obj$right_border, "\n",
    "penalized Z-Matrix: ", dim(obj$penalized_ZMatrix), "\n")
}

