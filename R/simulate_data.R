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
