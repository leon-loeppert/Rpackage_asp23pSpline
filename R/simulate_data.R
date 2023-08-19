#' Simulate Data
#'
#' Creates a dataframe dependend on a predefined function.
#'
#' @param func the number of the choosen function
#' @param size the amount of the datapoints
#' @return data frame
#' @examples
#' sim_dat ()
SimulateData <- function(func, n, min = 0, max = 25) {
  if (func <= 6) {
    
  x <- seq(min, max, length.out = n)
    
  if(func == 1) {y <- sin(0.4*x) + 0.2*x + rnorm(length(x), sd = 1, mean = 0)}
  
  if(func == 2) {
    
    x1 <- sample(seq(0, 11.99, 0.01), size = 0.3*n, replace = T)
    x2 <- sample(seq(12, 25, 0.01), size = 1.1*n, replace = T)
    x <- c(x1,x2)
    y <- ifelse(x < 12,
                0.1*(x-7)^(2)+3 + rnorm(length(x), sd = 1, mean = 0),
                sin(x)+0.5*x + rnorm(length(x), sd = 1.2, mean = 0))
    }
  
  if(func == 3) {y <- 12 *sin(0.15* x)+0.3* x + rnorm(length(x),sin(0.6*x),1) }
  if(func == 4) {y <- 10* cos(0.3 *x)+34 + rnorm(length(x),sd = sin(0.2*x)+2, mean = 0) }
  if(func == 5) {y <- -0.02*x^2 + 40*sin(0.2*x) + 0.2*x + rnorm(length(x), sd = sin(0.6*x) + 20, mean = 0)}
  if(func == 6) {y <- cos(0.4*x) + rnorm(length(x),0.03*x,mean = 0) }
  
  
  dat <- data.frame(x=x, y=y)
  dat <- dat[sample(nrow(dat), size = n, replace = F),]
  dat <- dat[order(dat$x), ]
  rownames(dat) <- seq(1, n)
  }
  
  else {
  
    cutoff1 <- max*0.2
    cutoff2 <- max*0.6
    stepsize <- 0.1
    
    x1 <- sample(seq(min, cutoff1 - stepsize, stepsize), size = 0.8*n, replace = T)
    x2 <- sample(seq(cutoff1, cutoff2 - stepsize, stepsize), size = 0.6*n, replace = T)
    x3 <- sample(seq(cutoff2, max, stepsize), size = n, replace = T)
  
  x <- c(x1,x2,x3)
  
  if(func == 7) {y <- ifelse(x<cutoff2,
                              3+45*cos(0.78*x) + rnorm(n = length(x1)+length(x2),sd=35),
                              exp(0.22*x) + rnorm(n = length(x3),sd = 25))}
  if(func == 8) {y <- ifelse(x >= cutoff2, 
                              2+10 * cos(0.5 * x) + 230  + rnorm(length(x2), sd = 25),
              ifelse(x < cutoff1, 
                     (5 * x) - 0.5 * x ^ 2 + 25 + rnorm(length(x3), sd = 22),
                     x ^2 + x*2.5 + rnorm(length(x1), sd = 40))) }
  if(func >= 9) {y <- ifelse(x < cutoff1, 
                    -3 * (x) + 0.5 * x ^ 2 - 3.5 + rnorm(length(x1), sd = 1.5),
           ifelse(x < cutoff2, 
                  -2+4 * sin(x) + rnorm(length(x2), sd = 3),
                  -1+ (3 * x) - 0.15 * x ^ 2 + rnorm(length(x3), sd = 3)))}
  
  
  #y<-scale(y)
  
  dat <- data.frame(x=x, y=y)
  dat <- dat[sample(nrow(dat), size = n, replace = F),]
  dat <- dat[order(dat$x), ]
  rownames(dat) <- seq(1, n)
  
  }
    
  
  return(dat)
  
}


