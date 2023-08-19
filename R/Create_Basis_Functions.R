# source helper file before: ----
source("./R/Helper_Functions.R")
source("./R/Simulate_Data.R")

# Implementation of basis functions: ----

#' CreateBasis
#'
#' Implementation of basis functions
#'
#' @param z data values
#' @param a start of the interval
#' @param b end of the interval
#' @param m number of knots
#' @param l degree of basis functions
#' @param first_run argument, if its the first run - important for the knots calculation
#' @return Z matrix with evaluated points B(z) at the data points z.
#' @examples
#' CreateBasis (z,1,20,20,3,TRUE)
CreateBasis <- function(z, a = min(z), b = max(z), m, l, first_run = TRUE, last_run = TRUE, knots_vec = NULL){
  
  if (first_run){
    knots_vec <- CreateKnots(a, b, m, equidistant = TRUE)
    
    if (l < 0){
      stop("l of the basis function needs to be positve.")
    } 
    
    if (m < 2) {
      stop("There must be m > 1 knots.")
    } 
    if (a > b) {
      stop("The left border must be smaller than the right border: a < b")
    } 
    if (a > min(z)) {
      warning("The left border a is set to min(z).")
      a <- min(z)
    } 
    if (b < max(z)) {
      warning("The right border b is set to max(z).")
      b <- max(z)
    }
    
    first_run <- FALSE
  } 
  
  d <- m + l - 1
  
  bmatrix <- matrix(0, ncol = d, nrow = length(z))
  if (l > 0){
    h <- (b-a)/(m-1)
    before <- knots_vec[1] - seq(1,l)*h
    before <- before[order(before)]
    after <- knots_vec[length(knots_vec)] + seq(1,l)*h
    knots_vec_ext <- c(before, knots_vec, after)
    
    # Creation of recursive basis matrix (one degree smaller):
    recbas <- CreateBasis(z, a, b, m, l-1, first_run, last_run = FALSE, knots_vec)
    
    for(j in 1:d){
      
      # @ hier ggf. ifelse() function?
      recursive_before <- 
        if (j-1 >= 1){
        recbas[, j-1]
      } else {
        rep(0, length(z))
      }
      
      recursive_contemp <- 
        if (j<d){
        recbas[, j]
      } else {
        rep(0, length(z))
      }
      
      bmatrix[, j] <-
        (z-knots_vec_ext[j])/(knots_vec_ext[j+l]-knots_vec_ext[j])*recursive_before +
        (knots_vec_ext[j+l+1]-z)/(knots_vec_ext[j+l+1]-knots_vec_ext[j+1])*recursive_contemp
    }
    
  } else if (l == 0) {
    b0 <- function(d, z, knots_vec){  
      d <- m + l - 1 #@ ggf. auskommentieren?
      bmatrix <- matrix(0, ncol = d, nrow = length(z))
      for(j in 1:d){
        bmatrix[, j] <-
          ind(z, m, knots_vec, j)
      }
      return(bmatrix)
    }
    bmatrix0 <- b0(d, z, knots_vec)
    return(bmatrix0)
  }
  
  if(last_run) {
    colnames(bmatrix) <- paste0("B", seq(1, d))
    Z <- bmatrix
    
    attr(Z, "degree") <- l
    attr(Z, "knots") <- m
    attr(Z, "knots_vec") <- knots_vec
    attr(Z, "number_basis_functions") <- d
    attr(Z, "z") <- z
    attr(Z, "n") <- length(z)
    attr(Z, "transformations") <- "none"
    
    return(Z)
  }
  
  return(bmatrix)
}

# Calculation of weighted basis matrix Z: ----

CreateWeightedBasis <- function(Z, weights, purpose) {
  weighted_Z <- Z %*% diag(c(weights))
  
  colnames(weighted_Z) <- paste0("W", colnames(Z))
  attributes(weighted_Z) <- attributes(Z)
  attr(weighted_Z, "transformations") <- "weighted"
  attr(weighted_Z, "purpose") <- purpose
  
  return(weighted_Z)
}

# Estimation of B-Spline location weights: ----

EstimateBSpline <- function(Z, y) {

  #calculate the weights with lmls estimation
  regdata <- data.frame(y = y, Z = Z)
  scale_formula <- as.formula(paste("~", paste(colnames(regdata)[-1], collapse = "+"), "-1"))
  B_model <- lmls(location = y ~ . -1, scale = scale_formula, data = regdata)
  
  weights <- B_model$coefficients
  
  weighted_Z_loc <- CreateWeightedBasis(Z, weights$location, purpose = "location")
  weighted_Z_scale <- CreateWeightedBasis(Z, weights$scale, purpose = "scale")

  fit <- B_model$fitted.values
  
  output <-
    list(
        data = 
          list(
            z = attributes(Z)$z,
            y = y
        ),
        basis_matrix = Z,
        weighted_basis =
          list(
            location = weighted_Z_loc,
            scale = weighted_Z_scale
          ),
        weights = 
           list(
             location = weights$location,
             scale = weights$scale
           ),
         fitted = 
           list(
             fitted_mu = fit$location,
             fitted_sigma = fit$scale
           )
    )
  
  class(output) <- "SplineEstimation"
  return(output)
}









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
    D <- diffmatrix(dim(Z)[2], 1) # First difference matrix of size k
    
    K <- t(D) %*% D #the k-th order penalty matrix K
    
    tZ <- t(Z)
    tZZ <- crossprod(Z)
  } else {
    list2env(optim_params, environment())
  }
  
  
  #calculate the weights
  PLS_estimator <- solve(tZZ + (lambda * K)) %*% tZ %*% y
  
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


