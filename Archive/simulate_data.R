#' Simulate Data
#'
#' Creates a dataframe dependend on a predefined function.
#'
#' @param func the number of the choosen function
#' @param size the amount of the datapoints
#' @return data frame
#' @examples

#@ WICHTIG: zusammengesetzte Funktionen müssen so konstruiert sein, dass sie an ihren cuttof points differenzierbar sind
#@ d.h. keine Sprünge! Das betrifft vor allem Funktionen 7,8 und 9. Das fällt in den Punkten nicht auf, aber in den Funktionswerten sieht man das.

#@ Hab hier alles angepasst auf den aktuellen Stand. 

GenerateData <- function(func, n = NULL, randomness = TRUE, x = NULL, min = 0, max = 25) {
  rand <- function(sd) {
    if(!randomness) {
      return(0)
    } else if (randomness) {
      rand <- 
        rnorm(n = length(x), sd = sd)
      return(rand)
    }
  }
  
  if(is.null(x)){
    if(is.null(n)) {
      stop("Argument \"n\" is missing, with no default")
    }
    if(randomness){
      x <- seq(min, max, length.out = n)
    } else{
      stop("Please provide x-vector.")
    } 
  } else {
    if(randomness){
      x <- x
      n <- length(x)
    } else {
      x <- seq(min(x), max(x), by = 0.001)
      n <- length(x)
    }
    
  }
  
  
  if (func <= 6) {
    
    
    # Function 1
    if (func == 1) {
      y <- sin(0.4 * x) + 0.2 * x + rand(sd = 1)
    }
    
    # Function 2
    if (func == 2) {
      x1 <- sample(seq(0, 11.99, 0.01),
                   size = 0.3 * n,
                   replace = T)
      x2 <- sample(seq(12, 25, 0.01), size = 1.1 * n, replace = T)
      x <- c(x1, x2)
      
      f1 <- function(x) {0.1 * (x - 7) ^ (2) + 3 + rand(sd = 1)}
      f2 <- function(x) {sin(x) + 0.5 * x + rand(sd = 1.2)}
      
      y <- ifelse(x < 0.48 * max,
                  f1(x),
                  f2(x))
    }
    
    # Function 3
    if (func == 3) {
      y <- 12 * sin(0.15 * x) + 0.3 * x + rand(sd = 2 + sin(max/10*sqrt(x))^2)
    }
    
    # Function 4
    if (func == 4) {
      y <- 10 * cos(0.3 * x) + 34 + rand(sd = sin(0.2 * x) + 2)
    }
    
    # Function 5
    if (func == 5) {
      y <- -0.02 * x ^ 2 + 40 * sin(0.2 * x) + 0.2 * x +
           rand(sd = sin(0.6 * x) + 20)
    }
    
    # Function 6
    if (func == 6) {
      y <- cos(0.4 * x) + rand(sd = 0.1 * x)
    }
  } else {
    cutoff1 <- max * 0.2
    cutoff2 <- max * 0.6
    stepsize <- 0.1
    
    
    n_x1 <- 0.6 * n
    n_x2 <- 0.4 * n
    n_x3 <- n
    
    x1 <-
      sample(seq(min, cutoff1 - stepsize, stepsize), size = n_x1, replace = T)
    x2 <-
      sample(seq(cutoff1, cutoff2 - stepsize, stepsize), size = n_x2, replace = T)
    x3 <-
      sample(seq(cutoff2, max, stepsize), size = n_x3, replace = T)
    
    
    
    
    x <- c(x1, x2, x3)
    
    # Function 7
    if (func == 7) {
      f1 <- function(x) {3 + 45 * cos(0.78 * x) + rand(sd = 30)}
      f2 <- function(x) {exp(0.22 * x) + rand(sd = 25)}
      
      y <- ifelse(x < cutoff2, f1(x), f2(x))
    }
    
    # Function 8
    if (func == 8) {
      f1 <- function(x) {2 + 10 * cos(0.5 * x) + 190  + rand(sd = 25)}
      f2 <- function(x) {max*sin(x) - x ^ 2 + 155 + rand(sd = 35)}
      f3 <- function(x) {1/max * x ^ 2 + x * 2.5 + rand(sd = 30)}
      
      y <- ifelse(x < cutoff1,
                  f1(x),
                  ifelse(x < cutoff2,
                         f2(x),
                         f3(x)))
    }
    
    # Function 9
    if (func >= 9) {
      f1 <- function(x) {-3 * x + 0.5 * x ^ 2 - 3.5 + rand(sd = 1.5)}
      f2 <- function(x) {-2 + 4 * sin(x) + rand(sd = 2)}
      f3 <- function(x) {(3 * x) - 0.15 * x ^ 2 + rand(sd = 4)}
      
      y <- ifelse(
        x < cutoff1,
        f1(x),
        ifelse(x < cutoff2,
               f2(x),
               f3(x))
      )
    }
  }
  
  #Dataframe
  dat <- data.frame(x = x, y = y)
  dat <- dat[sample(nrow(dat), size = n, replace = F), ]
  dat <- dat[order(dat$x),]
  rownames(dat) <- seq_along(dat$x)
  
  return(dat)
}
