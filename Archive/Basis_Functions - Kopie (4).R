# source helper file before

# Initialization:
a <- 0
b <- 4
m <- 5
degree <- 3
z <- seq(a, b, 0.05)

Basis <- function(z, a, b, m, degree, first_run = TRUE){
  
  if (degree < 0) {
    stop("Degree of the basis function needs to be positve.")
  } else if (degree > 4) {
    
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
  
  #if(first_run){
    knots <- createKnots(a, b, m, equidistant = TRUE)
    first_run <- FALSE
  #}
  
  l <- degree
  d <- m + l - 1
  
  bmatrix <- matrix(0, ncol = d, nrow = length(z))
  if(l > 0){
    h <- (b-a)/(m-1)
    before <- knots[1] - seq(1,l)*h
    before <- before[order(before)]
    after <- knots[length(knots)] + seq(1,l)*h
    knots_ext <- c(before, knots, after)
    
    for(j in 1:d){
      recursive_before <- if(j-1 >= 1){
        Basis(z, a, b, m, degree-1, first_run)[, j-1]
      } else {
        rep(0, length(z))
      }
      recursive_contemp <- if(j<d){
        Basis(z, a, b, m, degree-1, first_run)[, j]
      } else {
        rep(0, length(z))
      }
      
      bmatrix[, j] <-
        (z-knots_ext[j])/(knots_ext[j+l]-knots_ext[j])*recursive_before +
        (knots_ext[j+l+1]-z)/(knots_ext[j+l+1]-knots_ext[j+1])*recursive_contemp
    }
    
  } else if (l == 0) {
    b0 <- function(d, z, knots){  
      l=0
      d <- m + l - 1
      bmatrix <- matrix(0, ncol = d, nrow = length(z))
      for(j in 1:d){
        bmatrix[, j] <-
          ind(z, m, knots, j)
      }
      return(bmatrix)
    }
    return(b0(d,z,knots))
  }
  return(bmatrix)
}

X <- Basis(z, 0, 4, 5, 3)
plot_curves(z, X, tit="Basis Functions of Degree = 4")

