a <- 0
b <- 4
m <- 5
l <- 3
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
  before <- before[order(before)]
  after <- knots[length(knots)] + seq(1,l)*h
  knots_ext <- c(before, knots, after)
} 
knots_ext

bm <- length(knots)

# Indicator function
ind <- function(z, knots, j){
  if(j<d-l){
    ifelse(
      (knots[j] <= z & z < knots[j+1]),
      1,
      0
    )  
  } else { # damit die letzte BF bis zum Ende geht und den letzten Knoten included
    ifelse(
      (knots[j] <= z & z <= knots[j+1]),
      1,
      0
    ) 
  }
}

ind(z, knots, 4)

# Basis functions for degree l = 0

bmatrix <- matrix(0, ncol = d, nrow = length(z)) # create a matrix for the basis function values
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
B0 <- b0(d, z, knots)
B0

# Basis functions for degree l = 1


b1 <- function(d, z, knots){
  l=1
  d <- m + l - 1
  bmatrix <- matrix(0, ncol = d, nrow = length(z))
  if(l > 0){
    before <- knots[1] - seq(1,l)*h
    before <- before[order(before)]
    after <- knots[length(knots)] + seq(1,l)*h
    knots_ext <- c(before, knots, after)
  } 
  
  for(j in 1:d){
    recursive_vorher <- if(j-1 >= 1){
      b0(d-l, z, knots)[, j-1]
    } else {
      rep(0, length(z))
    }
    recursive_contemp <- if(j<d){
      b0(d-l, z, knots)[, j]
    } else {
      rep(0, length(z))
    }
    
    bmatrix[, j] <-
      (z-knots_ext[j])/(knots_ext[j+1]-knots_ext[j])*recursive_vorher +
      (knots_ext[j+2]-z)/(knots_ext[j+2]-knots_ext[j+1])*recursive_contemp
  }
  return(bmatrix)
}

B1 <- b1(d, z, knots)



# Basis functions for degree l = 2

b2 <- function(d, z, knots){
  l=2
  d <- m + l - 1
  bmatrix <- matrix(0, ncol = d, nrow = length(z))
  if(l > 0){
    before <- knots[1] - seq(1,l)*h
    before <- before[order(before)]
    after <- knots[length(knots)] + seq(1,l)*h
    knots_ext <- c(before, knots, after)
  } 

  for(j in 1:d){
    recursive_vorher <- if(j-1 >= 1){
      b1(d-l, z, knots)[, j-1]
    } else {
      rep(0, length(z))
    }
    recursive_contemp <- if(j<d){
      b1(d-l, z, knots)[, j]
    } else {
      rep(0, length(z))
    }
    #l=2
    #d <- m + l - 1
    cat(d)

    bmatrix[, j] <-
      (z-knots_ext[j])/(knots_ext[j+l]-knots_ext[j])*recursive_vorher +
      (knots_ext[j+l+1]-z)/(knots_ext[j+l+1]-knots_ext[j+1])*recursive_contemp
  }
  return(bmatrix)
}

B2 <- b2(d, z, knots)
B2


# Basis functions for degree l = 3

b3 <- function(d, z, knots){
  l=3
  d <- m + l - 1
  bmatrix <- matrix(0, ncol = d, nrow = length(z))
  if(l > 0){
    before <- knots[1] - seq(1,l)*h
    before <- before[order(before)]
    after <- knots[length(knots)] + seq(1,l)*h
    knots_ext <- c(before, knots, after)
  } 
  
  
  for(j in 1:d){
    recursive_vorher <- if(j-1 >= 1){
      b2(d-l, z, knots)[, j-1]
    } else {
      rep(0, length(z))
    }
    recursive_contemp <- if(j<d){
      b2(d-l, z, knots)[, j]
    } else {
      rep(0, length(z))
    }
    l=3
    d <- m + l - 1
    
    bmatrix[, j] <-
      (z-knots_ext[j])/(knots_ext[j+l]-knots_ext[j])*recursive_vorher +
      (knots_ext[j+l+1]-z)/(knots_ext[j+l+1]-knots_ext[j+1])*recursive_contemp
  }
  return(bmatrix)
}

B3 <- b3(d, z, knots)
B3


# Basis functions for degree l = 4

b4 <- function(d, z, knots){ # Funktionsname anpassen
  l=4 # anpassen
  d <- m + l - 1
  bmatrix <- matrix(0, ncol = d, nrow = length(z))
  if(l > 0){
    before <- knots[1] - seq(1,l)*h
    before <- before[order(before)]
    after <- knots[length(knots)] + seq(1,l)*h
    knots_ext <- c(before, knots, after)
  } 
  
  
  for(j in 1:d){
    recursive_vorher <- if(j-1 >= 1){
      b3(d-l, z, knots)[, j-1] # immer b3 anpassen
    } else {
      rep(0, length(z))
    }
    recursive_contemp <- if(j<d){
      b3(d-l, z, knots)[, j] # immer b3 anpassen
    } else {
      rep(0, length(z))
    }
    l=4 # anpassen
    d <- m + l - 1
    
    bmatrix[, j] <-
      (z-knots_ext[j])/(knots_ext[j+l]-knots_ext[j])*recursive_vorher +
      (knots_ext[j+l+1]-z)/(knots_ext[j+l+1]-knots_ext[j+1])*recursive_contemp
  }
  return(bmatrix)
}

B4 <- b4(d, z, knots) # anpassen
B4 # anpassen


# For arbitrary degree l:
l <- 4 # set me
a <- 0
b <- 4
m <- 5

z <- seq(a, b, 0.05)
d <- m + l - 1

myBF <- function(a, b, m, l){
  z <- seq(a, b, 0.05)
  d <- m + l - 1
  
  h = (b-a)/(m-1)
  
  knots <- c()
  for(j in 1:m){
    knots[j] <- a + (j-1)*h 
  }
  knots
  d <- m + l - 1
  
  ind <- function(z, knots, j){
    if(j<d-l){
      ifelse(
        (knots[j] <= z & z < knots[j+1]),
        1,
        0
      )  
    } else { # damit die letzte BF bis zum Ende geht und den letzten Knoten included
      ifelse(
        (knots[j] <= z & z <= knots[j+1]),
        1,
        0
      ) 
    }
  }
  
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
  
  if(l == 0){
    b0(d, z, knots)
  } 
  
  
  
}

myBF(a, b, m, 1)

