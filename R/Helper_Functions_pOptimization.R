#############################
# Helper Functions 
# for P-Spline optimization
#############################

# Definition of Log-Likelihood function:
#' LogLikelihood
#' 
#' Returns the Log-Likelihood (normal distribution) dependend on y, mu, and sigma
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
#' Returns the Score function values for mu (normal distribution) dependend on y, mu, and sigma
#' @noRd
#' @keywords internal
MuScore <- function(y, mu, sigma) {
  
  result <- (y - mu)/(sigma^2)
  return(result)
}

# Definition of score function for sigma:
#' SigmaScore
#' 
#' Returns the Score function values for Sigma (normal distribution) dependend on y, mu, and sigma
#' @noRd
#' @keywords internal
SigmaScore <- function(y, mu, sigma) {
  
  result <- (y - mu)^2/sigma^2 - 1
  return(result)
}

# Get target function for GAIC and GCV minimization w.r.t lambda
#' getTarget
#' 
#' Saves the target function (GAIC or GCV) for finding optimal lambda dependend on the input criterion. Input for "FindLambda". 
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
