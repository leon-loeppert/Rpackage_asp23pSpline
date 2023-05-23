
Basis <- function(z, knots, degree){ # d hier raus?
  l <- degree # difference
  d <- m + l - 1
  bmatrix <- matrix(0, ncol = d, nrow = length(z))
  if(l > 0){
    before <- knots[1] - seq(1,l)*h
    before <- before[order(before)]
    after <- knots[length(knots)] + seq(1,l)*h
    knots_ext <- c(before, knots, after)
    
    for(j in 1:d){
      recursive_before <- if(j-1 >= 1){
        Basis(z, knots, degree-1)[, j-1] # hier anstatt b1 b0 etc
      } else {
        rep(0, length(z))
      }
      recursive_contemp <- if(j<d){
        Basis(z, knots, degree-1)[, j] # hier anstatt b1 b etc
      } else {
        rep(0, length(z))
      }
      
      bmatrix[, j] <-
        (z-knots_ext[j])/(knots_ext[j+l]-knots_ext[j])*recursive_before +
        (knots_ext[j+l+1]-z)/(knots_ext[j+l+1]-knots_ext[j+1])*recursive_contemp
    } # j + l + 1 ist korrekt
    
  } else if (l == 0) {
    b0 <- function(d, z, knots){  
      l=0
      d <- m + l - 1
      bmatrix <- matrix(0, ncol = d, nrow = length(z))
      for(j in 1:d){
        bmatrix[, j] <-
          ind(z, knots, j)
      }
      return(bmatrix)
    }
    return(b0(d,z,knots))
  } else if (l < 0) {
    warning("Degree of the basis function needs to be positve.")
  }
  return(bmatrix)
}

Basis(z, knots, 2)
plot_curves(z, X, tit="Basis Functions Degree = 4")
