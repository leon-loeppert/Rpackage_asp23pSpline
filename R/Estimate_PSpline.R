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
