# We use equidistant knots

a <- 0 # min
b <- 4 # max
m <- 5 # number of knots
l <- 0 # degree of basis function: 0,1,2,3

# The domain [a,b] of z is split into m-1 intervals of width:
h = (b-a)/(m-1)

knots <- c()
for(j in 1:m){
  knots[j] <- a + (j-1)*h 
}
knots

# B-splines basis function for l=0:
z <- seq(a, b, 0.0001)
z
# There are d = m+l-1 basis functions
d <- m + l - 1


bmatrix <- matrix(NA, ncol = d, nrow = length(z)) # create a matrix for the basis function values

for(j in 1:(d)){ # warum nicht d-1 wie in der Formel??? Fehler??
  bmatrix[, j] <-
    ifelse(
      (z >= knots[j] & z < knots[j+1]),
      1,
      0
    )
}

# Basis function - degree = 0:

b0 <- function(a, b, m){
  z <- seq(a, b, 0.0001)
  
  h = (b-a)/(m-1)
  
  knots <- c()
  for(j in 1:m){
    knots[j] <- a + (j-1)*h 
  }
  
  m <- length(knots)
  d <- m + l - 1
  result <- matrix(NA, nrow = length(z), ncol = d)
  for(j in 1:(d)){ # warum nicht d-1 wie in der Formel??? Fehler??
    result[, j] <-
      ifelse(
        (z >= knots[j] & z < knots[j+1]),
        1,
        0
      )
  }
  return(result)
}

bmatrix <- b0(0, 4, 5) # m darf nicht 0 sein..(?)


ind <- function(z, knots, j){
  if(j>0 & j < m){
    ifelse(
      (z >= knots[j] & z < knots[j+1]),
      1,
      0
    ) 
  } else {
    return(rep(0, length(z)))
  }
}


l <- 1
a <- 0
b <- 4
m <- 5

z <- seq(a, b, 0.0001)
b1 <- function(a, b, m){
  
  l<-1
  h <-  (b-a)/(m-1)
  
  knots <- c()
  for(j in 1:m){
    knots[j] <- a + (j-1)*h 
  }
  before <- knots[1] - seq(1,l)*h
  after <- knots[length(knots)] + seq(1,l)*h
  knots_exp <- c(before, knots, after)
  knots_exp
  
  m <- length(knots)
  d <- m + l - 1
  result <- matrix(NA, nrow = length(z), ncol = d)
  
  for(j in (1+l):(m+l)) {# ???
    result[,j-1] <-
      (z-knots_exp[j-1])/(knots_exp[j]-knots_exp[j-1])*ind(z, knots_exp, j-1) +
      (knots_exp[j+1]-z)/(knots_exp[j+1]-knots_exp[j])*ind(z, knots_exp, j)
  }
  return(result)
}

bmatrix <- b1(a=50,b=100,m=5)









# Knot extension
knots
l <- 3
before <- knots[1] - seq(1:l)*h
after <- knots[length(knots)] + seq(1:l)*h
knots_exp <- c(before, knots, after)
knots_exp

# higher degrees:
l=2
result <- matrix(NA, nrow = length(z), ncol = d)

for(i in 1:l){
  for(j in (1+l):(m+l)) {# ???
    result[,j-1] <-
      (z-knots_exp[j-1])/(knots_exp[j]-knots_exp[j-1])*b1(0,4,5) +
      (knots_exp[j+1]-z)/(knots_exp[j+1]-knots_exp[j])*b1(0,4,5)
  }
  return(result)
}

