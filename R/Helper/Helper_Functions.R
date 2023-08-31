####################
# Helper Functions
####################

# load dependencies
library(ggplot2)
library(ggpubr)
library(ggtext)
library(lmls)

#' CreateKnots
#'
#' CreateKnots function generates a vector of knots for B-Spline or P-Spline basis functions.
#' The knots are calculated based on the given interval. For internal use only.
#'
#' @param a The start of the interval.
#' @param b The end of the interval.
#' @param m The number of knots to generate.
#' @param equidistant Boolean value, if the knots should be generated equidistantly (default TRUE).
#' @return A vector of knots for the basis functions.
#' @example 
#' CreateKnots(0,25,30,equidistant)
CreateKnots <- function(a, b, m, equidistant = TRUE) {
  
  # Calculate the step size (distance between knots); here: equidistant
  h <- (b - a) / (m - 1)
  
  knots <- c()
  # Loop through each knot index and calculate its value
  for (j in 1:m) {
    knots[j] <- a + (j - 1) * h
  }
  
  return(knots)
}


#' Indicator-Function
#'
#' Calculates the basis functions for degree 0.
#'
#' @param z Z-values of a data frame 
#' @param m Number of knots
#' @param knots List of knots
#' @param j Index of specific knot
#' @return List of knots are given
#' @examples
#' ind(z,20,knots,3)
ind <- function(z, m, knots, j) {
  d <- m - 1
  # Formula for all columns (basis functions) but the last
    # Note: next knot is not included
  if (j < m - 1) {
    ifelse((knots[j] <= z & z < knots[j + 1]),
           1,
           0)
  } else {
  # Formula for the last column (basis function)
    # such that lust basis function goes up to the end of the last knot, i.e., the end of the interval
    ifelse((knots[j] <= z & z <= knots[j + 1]),
           1,
           0)
  }
}


#' PenaltyMatrix
#'
#' PenaltyMatrix function generates a penalty matrix for regularization in spline smoothing.
#' The penalty matrix helps control the smoothness of the estimated spline function.
#'
#' @param k Number of parameters (basis matrices) or size of the difference matrix.
#' @param order Specified order of difference matrix. For P-Splines usually order = 2 is used.
#' @return A penalty matrix used for regularization in spline smoothing.
#' @examples
#' diffmatrix (42, 1)
# Create a difference matrix for k parameters of specified order
PenaltyMatrix <- function(k, order = 2) {
  # Calculate the difference matrix with specified order
  D <- diff(diag(k), diff = order)
  # Calculate the penalty matrix by taking the cross product of the difference matrix
  K <- crossprod(D)
  return(K)
}

