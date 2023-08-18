
# load the needed packages
library(ggplot2)
library(ggpubr)
library(ggtext)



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


#' Diffmatrix
#'
#' Create a difference matrix for the penalty term.
#'
#' @param k number of parameters or size of the difference matrix
#' @param order specified order of difference matrix
#' @return list of knots are given
#' @examples
#' diffmatrix (6,1)
# Create a difference matrix for k parameters of specified order
diffmatrix <- function(k, order){
  diff(diag(k), diff = order)
}


# Create a prediction for Spline
PredictSpline <-
  function(weighted_penalized_Z, optimization = FALSE) {
    f_hat <- rowSums(weighted_penalized_Z)
    
    if (!optimization) {
      attrZ <- attributes(weighted_penalized_Z)
      type <- attrZ$transformations
      
      attr(f_hat, "type") <-
        ifelse(type == "weighted", "B-Spline", "P-Spline")
      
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
#@ ?? was ist hier wirklich das return value??

