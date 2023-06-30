a <- 0 # min
b <- 4 # max
m <- 5 # number of knots
l <- 0 # degree of basis function: 0,1,2,3
z <- seq(a, b, 0.001)


ind <- function(z, knots, j){
  if(j > 0 & j <= m){
    ifelse(
      (z >= knots[j] & z < knots[j+1]),
      1,
      0
    ) 
  } else {
    return(rep(0, length(z)))
  }
}

b0 <- function(a, b, m){
  z <- seq(a, b, 0.001)
  
  h = (b-a)/(m-1)
  
  knots <- c()

  for(j in 1:m){
    knots[j] <- a + (j-1)*h 
  }
  before <- knots[1] - seq(1,l)*h
  after <- knots[length(knots)] + seq(1,l)*h
  knots_exp <- c(before, knots, after)
  
  m <- length(knots)
  d <- m - 1
  B <- matrix(NA, nrow = length(z), ncol = d)
  
  for(j in 1:(d)){ # warum nicht d-1 wie in der Formel??? Fehler??
    j <- j+l
    B[, j-l] <-
      ind(z, knots_exp, j)
  }
  return(B)
  
}
B0 <- b0(a=0,b=4,m=5)

library(tidyverse)
plot_curves(z, B0)


l=1
b1 <- function(a, b, m){
  z <- seq(a, b, 0.001)
  
  h = (b-a)/(m-1)
  
  knots <- c()
  
  
  for(j in 1:m){
    knots[j] <- a + (j-1)*h 
  }
  before <- knots[1] - seq(1,l)*h
  after <- knots[length(knots)] + seq(1,l)*h
  knots_exp <- c(before, knots, after)
  
  d <- m + l - 1
  B <- matrix(NA, nrow = length(z), ncol = d)
  
  for(j in (1+l):(d+1)) {# ???
    
    # if j>0 dann nehmen wir das von vorher; ansonsten 0
    B[,j-l] <-
      ifelse((j-1>0),
             (z-knots_exp[j-1])/(knots_exp[j]-knots_exp[j-1])*b0(a,b,m)[j-l-1],
             0) +
      (knots_exp[j+1]-z)/(knots_exp[j+1]-knots_exp[j])*b0(a,b,m)[j-l]
  }
  
  return(B)
}

B1 <- b1(0,4,5)
plot_curves(z, b1(0,4,5))

################
knots_exp
j = 1

Bla <- 
if(j-1>0){
  (z - knots_exp[j-1])/(knots_exp[j]-knots_exp[j-1])*b0(a,b,m)[,j-1]+
  (knots_exp[j+1]-z)/(knots_exp[j+1]-knots_exp[j])*b0(a,b,m)[,j]
}else{
  rep(0, times = length(z))
} 





