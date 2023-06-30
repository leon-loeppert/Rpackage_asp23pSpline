a <- 0
b <- 4
m <- 5
l <- 2
z <- seq(a, b, 0.05)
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
bmatrix <- matrix(0, ncol = d, nrow = length(z))
b1 <- function(d, z, knots){
  bmatrix <- matrix(0, ncol = bm-1, nrow = length(z))
  for(j in 1:(bm-2)){
    bmatrix[, j] <-
      (z-knots[j+l-1])/(knots[j+l]-knots[j+l-1])*b0(d, z, knots)[, j+l-1] +
      (knots[j+l+1]-z)/(knots[j+l+1]-knots[j+l])*b0(d, z, knots)[, j+l]
  }
  return(bmatrix)
}

B1 <- b1(d, z, knots)

# Basis functions for degree l = 2
bmatrix <- matrix(0, ncol = d, nrow = length(z))
b2 <- function(d, z, knots){
  for(j in 1:d){
    bmatrix[, j] <-
      (z-knots[j+l-1])/(knots[j+l]-knots[j+l-1])*b1(d, z, knots)[, j+l-1] +
      (knots[j+l+1]-z)/(knots[j+l+1]-knots[j+l])*b1(d, z, knots)[, j+l]
  }
  return(bmatrix)
}

B2 <- b2(d, z, knots)
