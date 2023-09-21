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
#' @param quantile_based logical. Specifies whether equidistant (\code{FALSE}) or 
#' quantile-based knots should be calculated (\code{TRUE}). 
#' The latter depend on the quantiles of the explanatory variable, which matches the distribution better since many knots are placed in areas where a large number of observations is observed.. 
#' @param z vector. If quantile-based is \code{TRUE}, the explanatory z-values have to be provided.
#' @return Vector of knots for the basis functions.
#' @keywords internal
#' @noRd
CreateKnots <- function(a, b, m, quantile_based = FALSE, z = NULL) {
  
  # Input validation
  if (!quantile_based) {
    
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

indBasis <- function(z, m, knots, j) {
  # Input validation
  if(length(knots) != m) {
    stop("It is required that the knots are as many as the inital given 'm'.")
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
#' @param d number of parameters (basis matrices) or size of the difference matrix.
#' @param order specified order of difference matrix. For P-Splines usually order = 2 is used.
#' @return penalty matrix used for regularization in spline smoothing.
#' @keywords internal
#' @noRd

PenaltyMatrix <- function(d, order = 2) {
  # Input validation
  if(d < 0) {stop("The number of parameters need to be positive (d > 0).")}
  if(order < 0) {stop("The order of the penalty matrix needs to be positive (order > 0)")}
  # Calculate the difference matrix with specified order
  D <- diff(diag(d), diff = order)
  # Calculate the penalty matrix by taking the cross product of the difference matrix
  K <- crossprod(D)
  return(K)
}

#############################
# Helper Functions 
# for Spline optimization
#############################

# Definition of Log-Likelihood function:
#' LogLikelihood
#' 
#' Returns the Log-Likelihood (normal distribution) dependent on y, mu, and sigma
#' @noRd
#' @keywords internal
LogLikelihood <- function(y, mu, sigma) {
  n <- length(y)
  LLH <-
    -0.5 * (n * log(2 * pi) + sum(((y - mu) / sigma) ^ 2)) - sum(log(sigma))
  return(LLH)
}

# Definition of score function for mu:
#' MuScore
#' 
#' Returns the Score function values for mu (normal distribution) dependent on y, mu, and sigma
#' @noRd
#' @keywords internal
MuScore <- function(y, mu, sigma) {
  result <- (y - mu)/(sigma^2)
  return(result)
}

# Definition of score function for log sigma
#' 
#' Returns the Score function values for log sigma (normal distribution) dependent on y, mu, and sigma
#' @noRd
#' @keywords internal
LogSigmaScore <- function(y, mu, sigma) {
  
  result <- ((y - mu)/sigma)^2 - 1
  return(result)
}

# Get target function for GAIC and GCV minimization w.r.t lambda
#' 
#' Saves the target function (GAIC or GCV) for finding optimal lambda dependent on the input criterion. Input for "FindLambda". 
#' @noRd
#' @keywords internal
getTarget <- function(criterion) {
  # Generalized Akaike Information Criterion
  if(criterion == "GAIC") {
    
    target <- function(lambda) {
      
      S <- Z %*% solve(tZWZ + (lambda * K)) %*% tZW #  Smoother Matrix
      trS <- sum(diag(S)) # effective degrees of freedom
      
      GAIC <- norm(sqrt_w_e - sqrt_w * (S %*% e), type = "F")^2 + GAIC_kappa * trS
      
      return(GAIC)
      
    }
    # Generalized Cross Validation
  } else if(criterion == "GCV") {
    
    target <- function(lambda) {
      
      S <- Z %*% solve(tZWZ + (lambda * K)) %*% tZW # Smoother Matrix
      trS <- sum(diag(S)) # effective degrees of freedom
      
      GCV <- n2 * norm(sqrt_w_e - sqrt_w * (S %*% e), type = "F")^2/(n - trS)^2
      
      return(GCV)
    }
    
  } else {
    stop("Minimization criterion must bei either \"GAIC\" or \"GCV\".")
  }
  
  return(target)
}

# Attempt to add gradient information to GAIC ----
# works but is not really faster than numerical approximation of gradient
# Constants:
#t2 <- W %*% e
#WZ <- W %*% Z
#tsqrt_w <- t(sqrt_w)
#t_e <- t(e)
#tsqrt_w2 <- tsqrt_w^2
# t3 <- t(t2) %*% Z
#
#gaic_grad <- function(lambda) {
#  T1 <- solve(lambda * K + tZWZ)
#  T2 <-  Z %*% T1 %*% K %*% T1 %*% tZW
#  result <- 
#    2 * (tsqrt_w2 * (t_e - t3 %*% t(T1) %*% tZ)) %*% T2 %*% e - 
#    sum(diag(T2))
#  
#  return(result)
#  
#}
# gradient derrived with the help of https://www.matrixcalculus.org/

