# load dependencies
library(ggplot2)
library(ggpubr)
library(ggtext)
library(lmls)
library(MASS) # @ mich dann auch löschen, wenn inverse() gelöscht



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
  function(estimation = NULL, parameter = "location") {
    
    if(parameter == "location") {
      weighted_Z <- estimation$weighted_basis$location
      prediction <- estimation$fitted$location
    } else if(parameter == "scale") {
      weighted_Z <- estimation$weighted_basis$scale
      prediction <- estimation$fitted$scale
    } else {
      stop("Parameter must be either location or scale.")
    }
    
      attr(prediction, "type") <- attributes(estimation)$type
      
    return(prediction)
  }


# @ Am Ende wieder löschen....
inverse <- function(matrix) {
  tryCatch(
    {
      solve(matrix)
    }, 
    error = function(e) {
      MASS::ginv(matrix)
    })
}

summary.SplineEstimation <- function(obj){
  
  cat("==============================================================\n")
  cat("------------------------", obj$type, "----------------------------\n")
  cat("==============================================================\n")
  
  # @laura add the data from the start
  cat("\n")
  cat("Data                        Inital\n")
  cat("                           degree: ", obj$inital$degree, "\n")
  cat("                            knots: ", obj$inital$knots, "\n")
  cat("        number of basis functions: ", obj$inital$number_basis_functions, "\n")
  cat("--------------------------------------------------------------\n")
  
  if(obj$type == "B-Spline") {
  
    cat(" \n")
    cat("Number of observations:", obj$N,"\n")
    cat("the algorithm took", obj$algorithm$iterations, "iterations to converge\n")
    cat(" \n")
    cat("Goodness of fit :\n")
    cat("        global deviance:", obj$goodness_of_fit$global_deviance,"\n")
    cat("                 loglik:", obj$goodness_of_fit$loglik,"\n")
    cat("                    AIC:", obj$goodness_of_fit$AIC,"\n")
    cat("                    SBC:", obj$goodness_of_fit$SBC,"\n")
    cat(" \n")
    cat(obj$df$fit, "df in the fit and", obj$df$residual, "df in the residuals\n")
    cat(" \n")
  
  }
  else if(obj$type == "P-Spline") {
    
    cat(" \n")
    cat("Penalization parameters:\n")
    cat("               location", obj$penalization_parameters$location, " \n")
    cat("                  scale", obj$penalization_parameters$scale, " \n")
    
    cat(" \n")
    cat("Number of observations:", obj$N,"\n")
    cat("the outer algorithm took", obj$algorithm$iterations$outer, "iterations to converge\n")
    cat("the inner mu avg algorithm took", obj$algorithm$iterations$inner_mu_avg, "iterations to converge\n")
    cat("the inner sigma avg algorithm took", obj$algorithm$iterations$inner_mu_avg, "iterations to converge\n")
    cat(" \n")
    cat("--------------------------------------------------------------\n")
    cat("\n")
    cat("Goodness of fit :\n")
    cat("         global deviance", obj$goodness_of_fit$global_deviance,"\n")
    cat("                  loglik", obj$goodness_of_fit$loglik,"\n")
    cat("                     AIC", obj$goodness_of_fit$AIC,"\n")
    cat("                     SBC", obj$goodness_of_fit$SBC,"\n")
    cat(" \n")
    cat("--------------------------------------------------------------\n")
    cat("\n")
    cat(obj$effective_df$fit, "effective df in the fit and \n")
    cat(obj$effective_df$residual, "effective df in the residuals\n")
    cat(" \n")
    
  }
}


