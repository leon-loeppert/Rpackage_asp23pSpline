CreateKnots <- function(a, b, m, equidistant = TRUE) {
  h <- (b-a)/(m-1)
  knots <- c()
  for(j in 1:m){
    knots[j] <- a + (j-1)*h 
  }
  return(knots)
}


ind <- function(z, m, knots, j){
  d <- m - 1
  if(j<m-1){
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

