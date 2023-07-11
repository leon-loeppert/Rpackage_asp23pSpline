# source helper file before: ----
source("./Helper_Functions.R")

# Implementation of basis functions: ----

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

CreateWeightedBasis <- function(l,d,z,knots,Z,y) {
  
  #d <- m + l - 1
  
  #Z <- CreateBasis(z, a = min(z), b = max(z), m, degree, first_run = TRUE)
  
  
  
  #calculate the weights
  weights <- solve(t(Z)%*%Z)%*%t(Z)%*%y
  
  #weighted Z values
  #z
  weighted_Z <- matrix(nrow = nrow(Z), ncol = ncol(Z))
  for (i in 1:length(weights)) {
    weighted_Z[,i] <- Z[,i]*weights[i]
  }
  
  return(weighted_Z)
  
  
}

# Implementation of penalized basis functions: ----

CreatePenalizedBasis <- function(Z,y,k, lambda) {
  
  #Z <- CreateBasis(z, a = min(z), b = max(z), m, degree, first_run = TRUE)
  
  D <- diffmatrix(k,1) #difference matrix of order 1 for k parameters
  
  K <- t(D)%*%D #the k-th order penalty matrix K 
  
  #calculate the weights
  penalty_estimator <- solve((t(Z)%*%Z) + (lambda * K))%*%t(Z)%*%y
  
  #weighted Z values
  #z
  penalty_Z <- matrix(nrow = nrow(Z), ncol = ncol(Z))
  for (i in 1:length(penalty_estimator)) {
    penalty_Z[,i] <- Z[,i]*penalty_estimator[i]
  }
  
  return(penalty_Z)
  
   
}
