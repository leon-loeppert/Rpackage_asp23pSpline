# Implementation of penalized basis functions via PWLS: ----

#' CreatePenalizedBasis
#'
#' Implementation of penalized basis functions via PWLS
#'
#' @param Z Z matrix with evaluated points B(z) at the data points z
#' @param y data values y
#' @param lambda penalty parameter
#' @return penalised Z matrix with evaluated points B(z) at the data points z and than penalized.
#' @examples
#' CreatePenalizedBasis (Z,data$y,lambda = 30)
CreatePenalizedBasis <- function(Z, y, lambda, optimization = FALSE, optim_params = NULL) {

  if(!optimization){
    K <- PenaltyMatrix(dim(Z)[2], 2)
    
    tZ <- t(Z)
    tZZ <- crossprod(Z)
  } else {
    list2env(optim_params, environment())
  }
  
  
  #calculate the weights
  PLS_estimator <- 
        inverse(tZZ + (lambda * K)) %*% tZ %*% y
  
  #weighted Z values
  PLS_Z <- Z %*% diag(c(PLS_estimator))
  
  if(!optimization){
    colnames(PLS_Z) <- colnames(Z)
    attributes(PLS_Z) <- attributes(Z)
    attr(PLS_Z, "transformations") <- "weighted and penalized"
    attr(PLS_Z, "lambda") <- lambda
  }
  
  return(PLS_Z)
  
}

# @ Please ignore me for now:
CreateWeightedPenalizedBasis <- function(Z, y, lambda, W, optimization = FALSE, optim_params = NULL) {

  if(!optimization){
    K <- PenaltyMatrix(dim(Z)[2], 2)
    
    tZ <- t(Z)
  } else {
    list2env(optim_params, environment())
  }
  
  
  #calculate the weights
  PWLS_estimator <- 
    solve(tZ %*% W %*% Z + (lambda * K)) %*% tZ %*% W %*% y # see Stans. et al 2017 (page 265)
  
  #weighted Z values
  PWLS_Z <- Z %*% diag(c(PWLS_estimator))
  
  if(!optimization){
    colnames(PWLS_Z) <- colnames(Z)
    attributes(PWLS_Z) <- attributes(Z)
    attr(PWLS_Z, "transformations") <- "weighted and penalized"
    attr(PWLS_Z, "lambda") <- lambda
    attr(PWLS_Z, "weights") <- PWLS_estimator
  }
  
  return(PWLS_Z)
  
}
