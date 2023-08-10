
#' CreateKnots
#'
#' A short description of what your function does.
#'
#' @param arg1 start of the interval
#' @param arg2 end of the interval
#' @param arg3 number of knots
#' @param arg4 argument, if the knots are equidistant or not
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

#'
#' A short description of what your function does.
#'
#' @param arg1 start of the interval
#' @param arg2 end of the interval
#' @param arg3 number of knots
#' @param arg4 argument, if the knots are equidistant or not
#' @return list of knots are given
#' @examples
#' CreateKnots (0,10,20,TRUE)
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

#'
#' A short description of what your function does.
#'
#' @param arg1 start of the interval
#' @param arg2 end of the interval
#' @param arg3 number of knots
#' @param arg4 argument, if the knots are equidistant or not
#' @return list of knots are given
#' @examples
#' CreateKnots (0,10,20,TRUE)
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

#'
#' A short description of what your function does.
#'
#' @param arg1 start of the interval
#' @param arg2 end of the interval
#' @param arg3 number of knots
#' @param arg4 argument, if the knots are equidistant or not
#' @return list of knots are given
#' @examples
#' CreateKnots (0,10,20,TRUE)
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

#'
#' A short description of what your function does.
#'
#' @param arg1 start of the interval
#' @param arg2 end of the interval
#' @param arg3 number of knots
#' @param arg4 argument, if the knots are equidistant or not
#' @return list of knots are given
#' @examples
#' CreateKnots (0,10,20,TRUE)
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

#'
#' A short description of what your function does.
#'
#' @param arg1 start of the interval
#' @param arg2 end of the interval
#' @param arg3 number of knots
#' @param arg4 argument, if the knots are equidistant or not
#' @return list of knots are given
#' @examples
#' CreateKnots (0,10,20,TRUE)
generate_polynomial_data <- function() {
    n <- 5000
    degree <- 3
    noise_sd <- 0.2
    number_knots <- 7
    
    lower_boundary <- -5
    upper_boundary <- 5
    
    
    
    # Generate x-values
    x <- seq(lower_boundary, upper_boundary, length.out = n)
    
    # Generate y-values based on a higher degree polynomial function with noise
    predictors_vector <- runif(degree, min = 1, max = 6)
    y <- poly(x, degree) %*% predictors_vector + rnorm(n, mean = 0, sd = noise_sd)
    
    data <- data.frame(x, y)
    return(data)
}

#'
#' A short description of what your function does.
#'
#' @param arg1 start of the interval
#' @param arg2 end of the interval
#' @param arg3 number of knots
#' @param arg4 argument, if the knots are equidistant or not
#' @return list of knots are given
#' @examples
#' CreateKnots (0,10,20,TRUE)
# Create a difference matrix for k parameters of specified order
diffmatrix <- function(k, order){
  diff(diag(k), diff = order)
}
