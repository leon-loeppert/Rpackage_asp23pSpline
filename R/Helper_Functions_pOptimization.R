
# Definition of Log-likelohood function:

LogLikelihood <- function(y, mu, sigma) {
  n <- length(y)
  LLH <- -(n/2) * log(2 * pi) - sum(log(sigma)) - 1/2 * sum(((y - mu) / sigma)^2)
  return(LLH)
}

# Definition of score function for mu:
MuScore <- function(y, mu, sigma) {
  
  result <- (y - mu)/(sigma^2)
  return(result)
}

# Definition of score function for sigma:
SigmaScore <- function(y, mu, sigma) {
  
  result <- (y - mu)^2/sigma^2 - 1
  return(result)
}

# Get target function for GAIC and MSE minimization w.r.t lambda
getTarget <- function(criterion) {
  if(criterion == "GAIC") {
    
    target <- function(lambda) {

      S <- Z %*% inverse(tZWZ + (lambda * K)) %*% tZW #  Smoother Matrix
      trS <- sum(diag(S)) # effective df
      
      GAIC <- norm(sqrt_w_e - sqrt_w * (S %*% e), type = "F")^2 + GAIC_kappa * trS
      
      return(GAIC)
      
      }
  } else if(criterion == "GCV") {
    
  target <- function(lambda) {

    S <- Z %*% inverse(tZWZ + (lambda * K)) %*% tZW # Smoother Matrix
    trS <- sum(diag(S)) # effective df
    
    GCV <- n2 * norm(sqrt_w_e - sqrt_w * (S %*% e), type = "F")^2/(n - trS)^2
      
    return(GCV)
  }
    
  } else {
    stop("Minimization criterion must bei either \"GAIC\" or \"GCV\".")
  }
  
  return(target)
}
