#' Sim_dat
#'
#' Creates a dataframe dependend on a predefined function.
#'
#' @param count the number of the choosen function
#' @return data frame
#' @examples
#' sim_dat ()
SimulateData <- function(count) {
  
  x <- seq(0,25,0.01)
  
  if (count <= 6) {
    
  if(count == 1) {y <- sin(0.3*x) + 0.1*x + rnorm(length(x), sd = 1, mean = 0)}
  if(count == 2) {y <- sin(0.2*x) + 0.1*x + 0.02*x^2 + rnorm(length(x), sd = (x)^2+1, mean = 0)}
  if(count == 3) {y <- 12 *sin(0.15* x)+0.3* x + rnorm(length(x),sin(0.6*x),1) }
  if(count == 4) {y <- 10* cos(0.3 *x)+34 + rnorm(length(x),sd = sin(0.2*x)+2, mean = 0) }
  if(count == 5) {y <- sin(0.2*x) + 0.2*x + rnorm(length(x), sd = sin(0.3*x)+1, mean = 0)}
  if(count == 6) {y <- cos(0.4*x) + rnorm(length(x),0.03*x,mean = 0) }
  
  
  df <- data.frame(x=x, y=y)
  dat <- df[sample(nrow(df), size = 0.25*nrow(df), replace = F),]
  dat <- dat[order(dat$x), ]
  #dat <- data.frame(x=x, y=y) 
  }
  
  else {
  
  x1 <- sample(seq(0, 4.9, 0.01), size = 600, replace = T)
  x2 <- sample(seq(5, 14.9, 0.01), size = 600, replace = T)
  x3 <- sample(seq(15, 24, 0.01), size = 800, replace = T)
  
  x <- c(x1,x2,x3)
  
  if(count == 7) {y <- ifelse(x < 15, 2+10 * cos(-0.4 * x) + rnorm(length(x2), sd = 34), 
              (2 * x) - 0.25 * x ^ 2 + 40 + rnorm(length(x3), sd = 45))}
  if(count == 8) {y <- ifelse(x > 14, 2+10 * cos(0.5 * x) + 250 + rnorm(length(x2), sd = 25),
              ifelse(x < 5, (5 * x) - 0.5 * x ^ 2 + 10 + rnorm(length(x3), sd = 22),
                     x ^2 + x*2.5 + rnorm(length(x1), sd = 13))) }
  else {y <- ifelse(x < 5, -3 * (x) + 0.5 * x ^ 2 + rnorm(length(x1), sd = 1.5),
           ifelse(x < 15, -2+4 * sin(x) + rnorm(length(x2), sd = 3),
                  -1+ (3 * x) - 0.15 * x ^ 2 + rnorm(length(x3), sd = 3)))}
  
  
  #y<-scale(y)
  
  
  
  df <- data.frame(x=x, y=y)
  dat <- df[sample(nrow(df), size = 0.25*nrow(df), replace = F),]
  dat <- data.frame(x=dat$x, y=dat$y)
  dat <- dat[order(dat$x), ]
  
  }
    
  
  
  #dat <- df[sample(nrow(df), size = 0.25*nrow(df), replace = F),]
  #dat <- data.frame(x=dat$x, y=dat$y)
  #dat <- dat[order(dat$x), ]
  
  return(dat)
  
}


