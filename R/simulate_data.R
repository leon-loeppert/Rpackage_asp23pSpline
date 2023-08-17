#' Simulate Data
#'
#' Creates a dataframe dependend on a predefined function.
#'
#' @param count the number of the choosen function
#' @param size the amount of the datapoints
#' @return data frame
#' @examples
#' sim_dat ()
SimulateData <- function(count, size) {
  
  n <- size
  
  
  if (count <= 6) {
    
  x <- seq(0,25,length.out = n)
    
  if(count == 1) {y <- sin(0.4*x) + 0.2*x + rnorm(length(x), sd = 1, mean = 0)}
  
  if(count == 2) {
    
    x1 <- sample(seq(0, 11.99, 0.01), size = 0.3*n, replace = T)
    x2 <- sample(seq(12, 25, 0.01), size = 1.1*n, replace = T)
    x <- c(x1,x2)
    y <- ifelse(x < 12,
                0.1*(x-7)^(2)+3 + rnorm(length(x), sd = 1, mean = 0),
                sin(x)+0.5*x + rnorm(length(x), sd = 1.2, mean = 0))
    }
  
  if(count == 3) {y <- 12 *sin(0.15* x)+0.3* x + rnorm(length(x),sin(0.6*x),1) }
  if(count == 4) {y <- 10* cos(0.3 *x)+34 + rnorm(length(x),sd = sin(0.2*x)+2, mean = 0) }
  if(count == 5) {y <- -0.02*x^2 + 40*sin(0.2*x) + 0.2*x + rnorm(length(x), sd = sin(0.6*x) + 20, mean = 0)}
  if(count == 6) {y <- cos(0.4*x) + rnorm(length(x),0.03*x,mean = 0) }
  
  
  df <- data.frame(x=x, y=y)
  dat <- df[sample(nrow(df), size = nrow(df), replace = F),]
  dat <- dat[order(dat$x), ]
  }
  
  else {
  
    x1 <- sample(seq(0, 4.99, 0.01), size = 0.8*n, replace = T)
    x2 <- sample(seq(5, 14.99, 0.01), size = 0.6*n, replace = T)
    x3 <- sample(seq(15, 25, 0.01), size = n, replace = T)
  
  x <- c(x1,x2,x3)
  
  if(count == 7) {y <- ifelse(x<15,
                              3+45*cos(0.78*x) + rnorm(length(x1)+length(x2),sd=35),
                              exp(0.22*x) + rnorm(length(x3),sd = 25))}
  if(count == 8) {y <- ifelse(x > 14, 
                              2+10 * cos(0.5 * x) + 230  + rnorm(length(x2), sd = 25),
              ifelse(x < 5, 
                     (5 * x) - 0.5 * x ^ 2 + 25 + rnorm(length(x3), sd = 22),
                     x ^2 + x*2.5 + rnorm(length(x1), sd = 40))) }
  if(count >= 9) {y <- ifelse(x < 5, 
                    -3 * (x) + 0.5 * x ^ 2 - 3.5 + rnorm(length(x1), sd = 1.5),
           ifelse(x < 15, 
                  -2+4 * sin(x) + rnorm(length(x2), sd = 3),
                  -1+ (3 * x) - 0.15 * x ^ 2 + rnorm(length(x3), sd = 3)))}
  
  
  #y<-scale(y)
  
  df <- data.frame(x=x, y=y)
  dat <- df[sample(nrow(df), size = 0.25*nrow(df), replace = F),]
  dat <- data.frame(x=dat$x, y=dat$y)
  dat <- dat[order(dat$x), ]
  
  }
    
  
  return(dat)
  
}


