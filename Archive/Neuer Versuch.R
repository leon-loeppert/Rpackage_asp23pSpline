a <- 0 # min
b <- 4 # max
m <- 5 # number of knots
l <- 0 # degree of basis function: 0,1,2,3
z <- seq(a, b, 0.001)
d <- m+l-1

knots


ind <- function(z, knots) {
  n <- length(z)
  d <- length(knots) - 1
  B <- matrix(0, ncol = d, nrow = n)
  
  for (i in 1:n) {
    for (j in 1:d) {
      if (z[i] >= knots[j] && z[i] < knots[j+1]) {
        B[i, j] <- 1
      }
    }
  }
  
  return(B)
}


ind(z, knots)
