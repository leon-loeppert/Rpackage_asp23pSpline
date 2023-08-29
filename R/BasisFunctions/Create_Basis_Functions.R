# Implementation of basis functions: ----

#' CreateBasis
#'
#' Implementation of basis functions
#'
#' @param z data values
#' @param a start of the interval; start of the x-values
#' @param b end of the interval; end of the y-values
#' @param m number of knots
#' @param l degree of basis functions
#' @param first_run argument, if its the first run - important for the knots calculation (default = TRUE)
#' @param last_run argument, if its the first run (default = TRUE)
#' @param knots_vec knots vector (default = NULL)
#' @return object with attributes (Z-Matrix, degree, knots, knots_vec, number of basis functions, z-values, n, transformation) 
#' @examples
#' CreateBasis (z,1,20,20,3)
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
    
    attr(Z, "interval") <- c(a, b)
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

# Implementation of weighted basis functions: ----

#' CreateWeightedBasis
#'
#' Implementation of weighted basis functions
#'
#' @param z data values
#' @param weights the calculated weights
#' @param purpose purpose of the calculated Basis ("weighted", "penalized")
#' @return object with attributes (weighted Z-Matrix, degree, knots, knots_vec, number of basis functions, z-values, n, transformation)
#' @examples
#' CreateWeightedBasis (Z, weights, "weighted")
CreateWeightedBasis <- function(Z, weights, parameter, penalized = FALSE) {
  weighted_Z <- Z %*% diag(c(weights))
  
  colnames(weighted_Z) <- paste0("W", colnames(Z))
  attributes(weighted_Z) <- attributes(Z)
  if(penalized) {
    attr(weighted_Z, "transformations") <- "weighted and penalized"
  } else {
    attr(weighted_Z, "transformations") <- "weighted"
  }

  attr(weighted_Z, "parameter") <- parameter 
  
  return(weighted_Z)
}

