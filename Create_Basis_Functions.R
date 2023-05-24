# source helper file before: ----
source("./Helper_Functions.R")

# Implementation of basis functions: ----

CreateBasis <- function(z, a = min(z), b = max(z), m, degree, first_run = TRUE){
    #@ ggf. hier default noch mal a und b anpassen; unten Warning message anpassen
  
  if (first_run){ #@ Hier noch warning messages einfügen
    knots_vec <<- CreateKnots(a, b, m, equidistant = TRUE)
    
    if (degree < 0){
      stop("Degree of the basis function needs to be positve.")
    } else if (degree > 3) {
      
      warning("This operation may take a while.\n  Using a lower degree for the basis functions is recommended.", 
              immediate. = T)
      response <- readline("Press Enter to continue or ESC to cancel: ")
      valid_response <- FALSE
      
      while (!valid_response) {
        if (response == "") {
          valid_response <- TRUE
          cat("Continuing with the operation...\n")
        } else {
          warning("Invalid response.", immediate. = TRUE)
          response <- readline("Press Enter to continue or ESC to cancel: ")
        }
      }
    }
    
    if (m < 2) {
      stop("There must be m > 1 knots.")
    } else if (m > 15){
      warning("This operation may take a while.\n  Using a lower number of knots is recommended.", 
              immediate. = T)
      response <- readline("Press Enter to continue or ESC to cancel: ")
      valid_response <- FALSE
      
      while (!valid_response) {
        if (response == "") {
          valid_response <- TRUE
          cat("Continuing with the operation...\n")
        } else {
          warning("Invalid response.", immediate. = TRUE)
          response <- readline("Press Enter to continue or ESC to cancel: ")
        }
      }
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
  
  l <- degree
  d <- m + l - 1
  
  bmatrix <- matrix(0, ncol = d, nrow = length(z))
  if (l > 0){
    h <- (b-a)/(m-1)
    before <- knots_vec[1] - seq(1,l)*h
    before <- before[order(before)]
    after <- knots_vec[length(knots_vec)] + seq(1,l)*h
    knots_vec_ext <- c(before, knots_vec, after)
    
    for(j in 1:d){
      
      # Creation of recursive basis matrix (one degree smaller):
      recbas <- CreateBasis(z, a, b, m, degree-1, first_run)
      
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
      l=0 #@ ggf. auskommentieren
      d <- m + l - 1 #@ ggf. auskommentieren
      bmatrix <- matrix(0, ncol = d, nrow = length(z)) #@ ggf. auskommentieren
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

