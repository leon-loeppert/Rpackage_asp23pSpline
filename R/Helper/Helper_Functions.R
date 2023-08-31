# load dependencies
library(ggplot2)
library(ggpubr)
library(ggtext)
library(lmls)

#' CreateKnots
#'
#' Create vector of knots. For internal use only.
#'
#' @param a Start of the interval
#' @param b End of the interval
#' @param m Number of knots
#' @param equidistant  Argument, if the knots are equidistant or not
#' @return List of knots are given
#' @examples
#' CreateKnots (0,10,20,TRUE)
CreateKnots <- function(a, b, m, equidistant = TRUE) {
  h <- (b - a) / (m - 1)
  knots <- c()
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
#' Create a penalty matrix based on difference matrix of a given order.
#'
#' @param k Number of parameters (basis matrices) or size of the difference matrix
#' @param order Specified order of difference matrix. For P-Splines usually order = 2 is used.
#' @return List of knots are given 
#' @examples
#' diffmatrix (42, 1)
# Create a difference matrix for k parameters of specified order
PenaltyMatrix <- function(k, order = 2) {
  D <- diff(diag(k), diff = order)
  K <- crossprod(D)
  return(K)
}



