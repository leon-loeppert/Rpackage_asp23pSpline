
#' CreateKnots
#'
#' A short description of what your function does.
#'
#' @param a start of the interval
#' @param b end of the interval
#' @param m number of knots
#' @param equidistant  argument, if the knots are equidistant or not
#' @return list of knots are given
#' @examples
#' CreateKnots (0,10,20,TRUE)
CreateKnots <- function(a, b, m, equidistant = TRUE) {
  h <- (b-a)/(m-1)
  knots <- c()
  for(j in 1:m){
    knots[j] <- a + (j-1)*h 
  }
  
  #left_outer <- seq(from = a -h * l, by = h,length.out = l)
  #right_outer<- seq(from = b +h, by = h, length.out = l)
  #knots <- c(left_outer, knots, right_outer)  

  return(knots)
}

#' ind
#'
#' Calculates the basis functions for degree 0.
#'
#' @param z z-values of a data frame 
#' @param m number of knots
#' @param knots list of knots
#' @param j index of specific knot
#' @return list of knots are given
#' @examples
#' ind(z,20,knots,3)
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

#' Sim_dat
#'
#' Creates a dataframe dependend on a predefined function.
#'
#' @return data frame
#' @examples
#' sim_dat ()
sim_dat <- function() {
  x <- seq(0,25,0.01)
  
  y <- sin(0.3*x) + 0.1*x + rnorm(length(x), sd = 1, mean = 0)
  
  #y<-scale(y)
  
  
  df <- data.frame(x=x, y=y)
  #dat <- df[sample(nrow(df), size = 0.25*nrow(df), replace = F),]
  #dat <- data.frame(x=dat$x, y=dat$y)
  #dat <- dat[order(dat$x), ]
  
  return(df)
  
}


#' Sim_dat_2
#'
#' Creates a dataframe dependend on a predefined function.
#'
#' @return data frame
#' @examples
#' sim_dat ()
sim_dat_2 <- function() {
  x <- seq(0,25,0.01)
  
  y <- sin(0.2*x) + 0.1*x + 0.02*x^2 + rnorm(length(x), sd = (x)^2+1, mean = 0)
  
  #y<-scale(y)
  
  
  df <- data.frame(x=x, y=y)
  #dat <- df[sample(nrow(df), size = 0.25*nrow(df), replace = F),]
  #dat <- data.frame(x=dat$x, y=dat$y)
  #dat <- dat[order(dat$x), ]
  
  return(df)
  
}


#' Simulate_data
#'
#' Creates a random dataframe (@ to be edited).
#'
#' @param seed random number
#' @return data frame
#' @examples
#' simulate_data (222)
simulate_data <- function(seed) {
  
  
  set.seed(seed)
  x1 <- sample(seq(0, 4.9, 0.01), size = 600, replace = T)
  x2 <- sample(seq(5, 14.9, 0.01), size = 600, replace = T)
  x3 <- sample(seq(15, 24, 0.01), size = 800, replace = T)
  
  x <- c(x1,x2,x3)
  
 
  
    if(seed > 1000) {
      y <- ifelse(x < 15,
              2+10 * cos(-0.4 * x) + rnorm(length(x2), sd = 34),
              (2 * x) - 0.25 * x ^ 2 + 40 + rnorm(length(x3), sd = 45))
    } else {
      y <- ifelse(x > 14,
                  2+10 * cos(0.5 * x) + 250 + rnorm(length(x2), sd = 25),
                  ifelse(x < 5,
                  (5 * x) - 0.5 * x ^ 2 + 10 + rnorm(length(x3), sd = 22),
                  x ^2 + x*2.5 + rnorm(length(x1), sd = 13)))
    }
  
  y<-scale(y)
  
  
  df <- data.frame(x=x, y=y)
  dat <- df[sample(nrow(df), size = 0.25*nrow(df), replace = F),]
  dat <- data.frame(x=dat$x, y=dat$y)
  dat <- dat[order(dat$x), ]
  
  return(dat)
  
}

#' Simulated_data2
#'
#' Creates a random dataframe (@ to be edited).
#'
#' @return data frame
#' @examples
#' simulate_data2 ()
simulate_data2 <- function() {
  #set.seed(1996)
  x1 <- sample(seq(0, 4.9, 0.01), size = 650, replace = T)
  x2 <- sample(seq(5, 14.9, 0.01), size = 350, replace = T)
  x3 <- sample(seq(15, 24, 0.01), size = 600, replace = T)
  
  x <- c(x1,x2,x3)
  
  y <-
    ifelse(x < 5,
           -3 * (x) + 0.5 * x ^ 2 + rnorm(length(x1), sd = 1.5),
           ifelse(x < 15,
                  -2+4 * sin(x) + rnorm(length(x2), sd = 3),
                  -1+ (3 * x) - 0.15 * x ^ 2 + rnorm(length(x3), sd = 3)
           )
    )
  
  y<-scale(y)
  
  
  df <- data.frame(x=x, y=y)
  dat <- df[sample(nrow(df), size = 0.25*nrow(df), replace = F),]
  dat <- data.frame(x=dat$x, y=dat$y)
  dat <- dat[order(dat$x), ]
  return(dat)
}


#' Diffmatrix
#'
#' Create a difference matrix for the penalty term.
#'
#' @param k number of parameters or size of the difference matrix
#' @param order specified order of difference matrix
#' @return list of knots are given
#' @examples
#' diffmatrix (6,1)
# Create a difference matrix for k parameters of specified order
diffmatrix <- function(k, order){
  diff(diag(k), diff = order)
}
