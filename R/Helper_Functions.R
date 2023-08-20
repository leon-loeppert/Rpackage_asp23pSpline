
# load dependencies
library(ggplot2)
library(ggpubr)
library(ggtext)
library(lmls)
library(MASS)



#' CreateKnots
#'
#' A short description of what your function does.
#'
#' @param a start of the interval
#' @param b end of the interval
#' @param m number of knots
#' @param equidistant  argument, if the knots are equidistant or not
#' @return list of knots are given
#' @examples
#' CreateKnots (0,10,20,TRUE)
CreateKnots <- function(a, b, m, equidistant = TRUE) {
  h <- (b-a)/(m-1)
  knots <- c()
  for(j in 1:m){
    knots[j] <- a + (j-1)*h 
  }
  
  #left_outer <- seq(from = a -h * l, by = h,length.out = l)
  #right_outer<- seq(from = b +h, by = h, length.out = l)
  #knots <- c(left_outer, knots, right_outer)  

  return(knots)
}

#' Indicatorfunction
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
ind <- function(z, m, knots, j){
  d <- m - 1
  if(j<m-1){
    ifelse(
      (knots[j] <= z & z < knots[j+1]),
      1,
      0
    )  
  } else { # damit die letzte BF bis zum Ende geht und den letzten Knoten included
    ifelse(
      (knots[j] <= z & z <= knots[j+1]),
      1,
      0
    ) 
  }
}


#' PenaltyMatrix
#'
#' Create a penalty matrix with difference matrix of a given order.
#'
#' @param k number of parameters or size of the difference matrix
#' @param order specified order of difference matrix. For P-Splines usually order = 2 is taken.
#' @return list of knots are given 
#' @examples
#' diffmatrix (42, 1)
# Create a difference matrix for k parameters of specified order
PenaltyMatrix <- function(k, order = 2){
  D <- diff(diag(k), diff = order)
  K <- crossprod(D)
  return(K)
}


# Create a prediction for Spline
PredictSpline <-
  function(estimation = NULL, weighted_penalized_Z = NULL, type = "location", optimization = FALSE) {
    
    if(is.null(weighted_penalized_Z) & !is.null(estimation) & class(estimation) == "SplineEstimation") {
      input <- estimation
      weighted_penalized_Z <- input$weighted_basis$location
      f_hat <- input$fitted$fitted_mu
    } else if(!is.null(weighted_penalized_Z) & is.null(estimation) & class(weighted_penalized_Z)[1] == "matrix"){
      input <- weighted_penalized_Z
      f_hat <- rowSums(input)
    }
    
    if (!optimization) {
      attrZ <- attributes(weighted_penalized_Z)
      type <- attrZ$transformations
      
      attr(f_hat, "type") <-
        ifelse(type == "weighted and penalized", "P-Spline", "B-Spline")
      
      if (type == "weighted and penalized") {
        attr(f_hat, "lambda") <- attributes(weighted_penalized_Z)$lambda
      }
      attr(f_hat, "basis_function_info") <- 
        list(
          degree = attrZ$degree,
          knots = attrZ$knots,
          number_basis_functions = attrZ$number_basis_functions,
          n = attrZ$n
        )
    }
    return(f_hat)
  }



inverse <- function(matrix) {
  tryCatch(
    {
      solve(matrix)
    }, 
    error = function(e) {
      MASS::ginv(matrix)
    })
}