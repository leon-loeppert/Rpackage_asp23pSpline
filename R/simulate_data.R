#' Simulate Data
#'
#' Creates a dataframe dependend on a predefined function.
#'
#' @param func the number of the choosen function
#' @param size the amount of the datapoints
#' @return data frame
#' @examples
SimulateData <- function(func, n, min = 0, max = 25) {
  if (func <= 6) {
    x <- seq(min, max, length.out = n)
    
    # Function 1
    if (func == 1) {
      y <- sin(0.4 * x) + 0.2 * x + rnorm(length(x), sd = 1)
    }
    
    # Function 2
    if (func == 2) {
      x1 <- sample(seq(0, 11.99, 0.01),
                   size = 0.3 * n,
                   replace = T)
      x2 <- sample(seq(12, 25, 0.01), size = 1.1 * n, replace = T)
      x <- c(x1, x2)
      
      f1 <- function(x) {0.1 * (x - 7) ^ (2) + 3 + rnorm(length(x), sd = 1)}
      f2 <- function(x) {sin(x) + 0.5 * x + rnorm(length(x), sd = 1.2)}
      
      y <- ifelse(x < 0.48 * max,
                  f1(x),
                  f2(x))
    }
    
    # Function 3
    if (func == 3) {
      y <- 12 * sin(0.15 * x) + 0.3 * x + rnorm(length(x), sin(0.6 * x))
    }
    
    # Function 4
    if (func == 4) {
      y <- 10 * cos(0.3 * x) + 34 + rnorm(length(x), sd = sin(0.2 * x) + 2)
    }
    
    # Function 5
    if (func == 5) {
      y <- -0.02 * x ^ 2 + 40 * sin(0.2 * x) + 0.2 * x +
           rnorm(length(x), sd = sin(0.6 * x) + 20)
    }
    
    # Function 6
    if (func == 6) {
      y <- cos(0.4 * x) + rnorm(length(x), 0.03 * x)
    }
  } else {
    cutoff1 <- max * 0.2
    cutoff2 <- max * 0.6
    stepsize <- 0.1
    
    
    n_x1 <- 0.8 * n
    n_x2 <- 0.6 * n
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
      f1 <- function(x) {3 + 45 * cos(0.78 * x) + rnorm(n = length(x), sd = 35)}
      f2 <- function(x) {exp(0.22 * x) + rnorm(n = length(x), sd = 25)}
      
      y <- ifelse(x < cutoff2, f1(x), f2(x))
    }
    
    # Function 8
    if (func == 8) {
      f1 <- function(x) {2 + 10 * cos(0.5 * x) + 230  + rnorm(length(x), sd = 25)}
      f2 <- function(x) {(5 * x) - 0.5 * x ^ 2 + 25 + rnorm(length(x), sd = 22)}
      f3 <- function(x) {x ^ 2 + x * 2.5 + rnorm(n = length(x), sd = 40)}
      
      y <- ifelse(x < cutoff1,
                  f1(x),
                  ifelse(x < cutoff2,
                         f2(x),
                         f3(x)))
    }
    
    # Function 9
    if (func >= 9) {
      f1 <- function(x) {-3 * x + 0.5 * x ^ 2 - 3.5 + rnorm(length(x), sd = 1.5)}
      f2 <- function(x) {-2 + 4 * sin(x) + rnorm(length(x), sd = 3)}
      f3 <- function(x) {-1 + (3 * x) - 0.15 * x ^ 2 + rnorm(length(x), sd = 3)}
      
      y <- ifelse(
        x < cutoff1,
        f1(x),
        ifelse(x < cutoff2,
               f2(x),
               f3(x))
      )
    }
  }
  
  dat <- data.frame(x = x, y = y)
  dat <- dat[sample(nrow(dat), size = n, replace = F), ]
  dat <- dat[order(dat$x),]
  rownames(dat) <- seq(1, n)
  
  return(dat)
}
