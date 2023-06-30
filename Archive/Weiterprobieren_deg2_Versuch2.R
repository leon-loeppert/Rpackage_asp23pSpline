a <- 0
b <- 4
m <- 5
l <- 2
z <- seq(a, b, 0.01)
d <- m + l - 1

h = (b-a)/(m-1)

knots <- c()
for(j in 1:m){
  knots[j] <- a + (j-1)*h 
}
knots

# Knot extension
if(l > 0){
  before <- knots[1] - seq(1,l)*h
  before <- before[order(before)]
  after <- knots[length(knots)] + seq(1,l)*h
  knots <- c(before, knots, after)
} 
knots

bm <- length(knots)

# Indicator function
ind <- function(z, knots, j){
  ifelse(
    (z >= knots[j] & z < knots[j+1]),
    1,
    0
  ) 
}

ind(z, knots, 4)

# Basis functions for degree l = 0
bmatrix <- matrix(0, ncol = bm-1, nrow = length(z)) # create a matrix for the basis function values
b0 <- function(d, z, knots){  
  bmatrix <- matrix(0, ncol = bm-1, nrow = length(z))
  for(j in 1:(bm-1)){
    bmatrix[, j] <-
      ind(z, knots, j)
  }
  return(bmatrix)
}
B0 <- b0(d, z, knots)
B0

# Basis functions for degree l = 1
bmatrix <- matrix(0, ncol = bm-1, nrow = length(z))
b1 <- function(d, z, knots){
  for(j in l:bm-l-1){
    bmatrix[, j] <-
      (z-knots[j+l-1])/(knots[j+l]-knots[j+l-1])*b0(d, z, knots)[, j-1] +
      (knots[j+l+1]-z)/(knots[j+l+1]-knots[j+l])*b0(d, z, knots)[, j]
  }
  return(bmatrix)
}

B1 <- b1(d, z, knots)
B1

