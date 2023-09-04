####################
# Helper Functions
####################

#' CreateKnots
#'
#' CreateKnots function generates a vector of knots for B-Spline or P-Spline basis functions.
#' The knots are calculated based on the given interval. For internal use only.
#'
#' @import stats
#' @param a start of the interval.
#' @param b end of the interval.
#' @param m number of knots to generate.
#' @param quantile_based logical. specifies whether quantile-based knots should be calculated (TRUE) or equidistant (FALSE) 
#' @param z vector. if quantile-based is TRUE, the z-values have to be provided.
#' on quantiles of the explanatory variable. Adapts better to its distribution 
#' since many knots are placed in areas where a large number of observations is observed 
#' (default is FALSE, which are equidistant knots).
#' @return vector of knots for the basis functions.
#' @keywords internal
#' @noRd
CreateKnots <- function(a, b, m, quantile_based = FALSE, z = NULL) {
  
  if (!quantile_based) {
    
    if(a > b) {
      x <- a
      a <- b
      b <- x
      
      warning("The lower boundary `a` should be smaller than the upper boundary `b`. The boundaries were changed.")
    }
    
    # Calculate the equidistant step size (distance between knots)
    h <- (b - a) / (m - 1)
    
    # Calculation of equidistant knot vector
    knots <- a + (0:(m - 1)) * h
    
    
    
  } else {
    # Calculation of quantile-based knot vector
    if (is.null(z)) {
      stop("If quantile-based knot calculation is desired, vector of z-values has to be provided.")
    }
    knots <- stats::quantile(z, (1:m - 1)/(m-1))
  }
  return(knots)
}


#' Indicator-Function
#' 
#' Calculates the basis functions for degree 0.
#' @param z vector of data z-values
#' @param m number of knots
#' @param knots vector of knots
#' @param j current number of the basis function we look at
#' @keywords internal
#' @noRd
ind <- function(z, m, knots, j) {
  
  if(length(knots) != m) {
    stop("It is required that the knots are as many as the inital given `m`.")
  }
  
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
#' @param k number of parameters (basis matrices) or size of the difference matrix.
#' @param order specified order of difference matrix. For P-Splines usually order = 2 is used.
#' @return penalty matrix used for regularization in spline smoothing.
#' @keywords internal
#' @noRd

PenaltyMatrix <- function(k, order = 2) {
  if(k < 0) {stop("The number of parameters need to be positiv (k > 0).")}
  if(order < 0) {stop("The order of the penalty matrix needs to be positiv (order > 0)")}
  # Calculate the difference matrix with specified order
  D <- diff(diag(k), diff = order)
  # Calculate the penalty matrix by taking the cross product of the difference matrix
  K <- crossprod(D)
  return(K)
}

