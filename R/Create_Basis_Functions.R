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
CreateBasis <- function(z, a = min(z), b = max(z), m, l, first_run = TRUE){

  if (first_run){
    knots_vec <<- CreateKnots(a, b, m, equidistant = TRUE)
    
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
    recbas <- CreateBasis(z, a, b, m, l-1, first_run)
    
    for(j in 1:d){
      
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
      d <- m + l - 1 #@ ggf. auskommentieren
      bmatrix <- matrix(0, ncol = d, nrow = length(z))
      for(j in 1:d){
        bmatrix[, j] <-
          ind(z, m, knots_vec, j)
      }
      return(bmatrix)
    }
    return(b0(d,z,knots_vec))
  }
  return(bmatrix)
}

# Implementation of weighted basis functions: ----

#' CreateWeightedBasis
#'
#' Implementation of weighted basis functions
#'
#' @param l degree of the basis functions
#' @param d nukber of the basis functions
#' @param z data values x
#' @param knots list with knots
#' @param Z Z matrix with evaluated points B(z) at the data points z
#' @param y data values y
#' @return weighted Z matrix with evaluated points B(z) at the data points z and than weighted.
#' @examples
#' CreateWeightedBasis (3,12,z,knots,Z,data$y)
CreateWeightedBasis <- function(Z, y) {

  #calculate the weights
  gamma <- solve(t(Z) %*% Z) %*% t(Z) %*% y
  
  #weighted Z values
  #z
  weighted_Z <- Z %*% diag(c(gamma))
  
  return(weighted_Z)
  
  
}

# Implementation of penalized basis functions via PWLS: ----

#' CreatePenalizedBasis
#'
#' Implementation of penalized basis functions via PWLS
#'
#' @param Z Z matrix with evaluated points B(z) at the data points z
#' @param y data values y
#' @param k size of the difference matrix
#' @param lambda penalty parameter
#' @return penalised Z matrix with evaluated points B(z) at the data points z and than penalized.
#' @examples
#' CreatePenalizedBasis (Z,data$y,k=2,lambda = 30)
CreatePenalizedBasis <- function(Z, y, lambda) {
  #Z <- CreateBasis(z, a = min(z), b = max(z), m, degree, first_run = TRUE)
  
  
  D <- diffmatrix(dim(Z)[2], 1) # First difference matrix of size k
  
  K <- t(D) %*% D #the k-th order penalty matrix K
  
  #calculate the weights
  PLS_estimator <- solve((t(Z) %*% Z) + (lambda * K)) %*% t(Z) %*% y
  
  #weighted Z values
  PLS_Z <- Z %*% diag(c(PLS_estimator))
  
  
  return(PLS_Z)
  
}



# Implementation of weighted and penalized basis functions via: ----

#' CreateWeightedPenalizedBasis
#'
#' Implementation of weighted and penalized basis functions:
#'
#' @param Z Z matrix with evaluated points B(z) at the data points z
#' @param y data values y
#' @param lambda penalisation term for penalized basis functions
#' @return penalised Z matrix with evaluated points B(z) at the data points z and than penalized.
#' @examples
#' CreateWeightedPenalizedBasis (Z,data$y,lambda = 30)
#' CreateWeightedPenalizedBasis (Z, y)
CreateWeightedPenalizedBasis <- function(Z,y,lambda = 0) {
  
  ##weighted basis function
  #if lambda = 0 --> weighted
  
  
  ##penalized basis function
  #if(lambda != 0) { 
    
    D <- diffmatrix(dim(Z)[2], 1) # First difference matrix of size k
    
    K <- t(D) %*% D #the k-th order penalty matrix K
    
  #}
  
  #calculate the weights
  gamma <- solve((t(Z) %*% Z) + (lambda * K)) %*% t(Z) %*% y
  
  #weighted Z values
  returned_Z <- Z %*% diag(c(gamma))
  
  return(returned_Z)
  
}
