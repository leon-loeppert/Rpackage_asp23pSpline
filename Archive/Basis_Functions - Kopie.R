a <- 0
b <- 4
m <- 5
degree <- 3
#z <- seq(a, b, 0.05)



Basis <- function(z, a, b, m, degree, first_run = TRUE){ # d hier raus?
  
  #if(first_run) {
  #  #z <- seq(a, b, 0.05)
  #  
  #  createKnots(a, b, m, equidistant = TRUE)
  #}
  
  l <- degree # difference
  d <- m + l - 1
  bmatrix <- matrix(0, ncol = d, nrow = length(z))
  if(l > 0){
    #if(l > 5) {
    #  # Display a warning message
    #  warning("This operation may take a while. Using a lower degree for the basis functions is recommended. \n")
    #  
    #  # Wait for user input
    #  response <- readline("Press Enter to continue or ESC to cancel: ")
    #  
    #  # Check user's response
    #  if (response == "\033") {
    #    stop("Operation canceled.")
    #  } 
    #}
    before <- knot_vec[1] - seq(1,l)*h
    before <- before[order(before)]
    after <- knot_vec[length(knot_vec)] + seq(1,l)*h
    knot_vec_ext <- c(before, knot_vec, after)
    
    for(j in 1:d){
      recursive_before <- if(j-1 >= 1){
        Basis(z, a, b, m, degree-1, first_run = FALSE)[, j-1] # hier anstatt b1 b0 etc
      } else {
        rep(0, length(z))
      }
      recursive_contemp <- if(j<d){
        Basis(z, a, b, m, degree-1, first_run = FALSE)[, j] # hier anstatt b1 b etc
      } else {
        rep(0, length(z))
      }
      
      bmatrix[, j] <-
        (z-knot_vec_ext[j])/(knot_vec_ext[j+l]-knot_vec_ext[j])*recursive_before +
        (knot_vec_ext[j+l+1]-z)/(knot_vec_ext[j+l+1]-knot_vec_ext[j+1])*recursive_contemp
    } # j + l + 1 ist korrekt
    
  } else if (l == 0) {
    b0 <- function(d, z, knot_vec){  
      l=0
      d <- m + l - 1
      bmatrix <- matrix(0, ncol = d, nrow = length(z))
      for(j in 1:d){
        bmatrix[, j] <-
          ind(z, knot_vec, j)
      }
      return(bmatrix)
    }
    return(b0(d,z,knot_vec))
  } else if (l < 0) {
    stop("Degree of the basis function needs to be positve.")
  }
  return(bmatrix)
}

X <- Basis(z, 0, 4, 5, 1)
plot_curves(z, X, tit="Basis Functions Degree = 4")
