# load dependencies
library(ggplot2)
library(ggpubr)
library(ggtext)
library(lmls)

#' CreateKnots
#'
#' Create vector of knots. For internal use only.
#'
#' @param a start of the interval
#' @param b end of the interval
#' @param m number of knots
#' @param equidistant  argument, if the knots are equidistant or not
#' @return list of knots are given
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
#' @param z z-values of a data frame 
#' @param m number of knots
#' @param knots list of knots
#' @param j index of specific knot
#' @return list of knots are given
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
#' @param k number of parameters (basis matrices) or size of the difference matrix
#' @param order specified order of difference matrix. For P-Splines usually order = 2 is used.
#' @return list of knots are given 
#' @examples
#' diffmatrix (42, 1)
# Create a difference matrix for k parameters of specified order
PenaltyMatrix <- function(k, order = 2) {
  D <- diff(diag(k), diff = order)
  K <- crossprod(D)
  return(K)
}



