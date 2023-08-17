
#----------------------
## plot the data : ----
par(mfrow = c(3, 3))

for (count in 1:9) {
dat <- SimulateData(count, 400)
plot(dat)
}

par(mfrow = c(1, 1))

#############################
#----------------------
## plot the data : ----
## real vs. estimated p-spline
## 9 data samples in one plot

par(mfrow = c(3, 3))

for (count in 1:9) {
  data <- SimulateData(count,500)
  plot(data)
  x <- data$x
  
  if(count == 1) { y <- sin(0.4*x) + 0.2*x  }
  if(count == 2) { y <- ifelse(x < 12, 0.1*(x-7)^(2)+3, sin(x)+0.5*x)}
  if(count == 3) { y <- 12 *sin(0.15* x)+0.3* x }
  if(count == 4) { y <- 10* cos(0.3 *x)+34}
  if(count == 5) { y <- -0.02*x^2 + 40*sin(0.2*x) + 0.2*x }
  if(count == 6) { y <- cos(0.4*x)  }
  if(count == 7) { y <- ifelse(x<15, 3+45*cos(0.78*x), exp(0.22*x) )}
  if(count == 8) { y <- ifelse(x > 14, 2+10 * cos(0.5 * x) + 230,
                               ifelse(x < 5, 
                                     (5 * x) - 0.5 * x ^ 2 + 25,
                                      x ^2 + x*2.5 ))}
  else if(count >= 9) { y <- ifelse(x < 5, -3 * (x) + 0.5 * x ^ 2 - 3.5 ,
                               ifelse(x < 15,
                                      -2+4 * sin(x) ,
                                      -1+ (3 * x) - 0.15 * x ^ 2 ))}
  
  data_real_line <- data.frame(x = x, fun_x = y)
  
  
  z <- data$x 
  y <- data$y
  a <- min(z)
  b <- max(z) 
  m <- 40
  l <- 3 
  d <- m + l - 1
  lambda <- 0
  
  
  Z <- CreateBasis(z, a, b, m, l)
  weighted_Z <- CreateWeightedPenalizedBasis(Z, y)
  
  f_hat <- spline_predict(weighted_Z)
  
  lambda <- 20
  PLS_Z <- CreateWeightedPenalizedBasis(Z, data$y, lambda) 
  
  
  
  B_est <- apply(weighted_Z, 1, sum) # B spline mu hat
  P_est <- apply(PLS_Z, 1, sum) # P spline mu hat
  
  
  
  
  lines(x, P_est, type = "l", col = "blue", lwd = 2)
  lines(x, B_est, type = "l", col = "forestgreen", lwd = 2)
  
  
  lines(data_real_line$x, data_real_line$fun_x, col = "red", lwd = 2)
  
  
  
  
}

par(mfrow = c(1,1))

#----------------------
## plot the data : ----
## real vs. estimated p-spline
## each data sample in a plot

par(mfrow = c(1, 1))

for (count in 1:9) {
  data <- SimulateData(count,500)
  plot(data)
  x <- data$x
  
  if(count == 1) { y <- sin(0.4*x) + 0.2*x  }
  if(count == 2) { y <- ifelse(x < 12, 0.1*(x-7)^(2)+3, sin(x)+0.5*x)}
  if(count == 3) { y <- 12 *sin(0.15* x)+0.3* x }
  if(count == 4) { y <- 10* cos(0.3 *x)+34}
  if(count == 5) { y <- -0.02*x^2 + 40*sin(0.2*x) + 0.2*x }
  if(count == 6) { y <- cos(0.4*x)  }
  if(count == 7) { y <- ifelse(x<15, 3+45*cos(0.78*x), exp(0.22*x) )}
  if(count == 8) { y <- ifelse(x > 14, 2+10 * cos(0.5 * x) + 230,
                               ifelse(x < 5, 
                                      (5 * x) - 0.5 * x ^ 2 + 25,
                                      x ^2 + x*2.5 ))}
  else if(count >= 9) { y <- ifelse(x < 5, -3 * (x) + 0.5 * x ^ 2 - 3.5 ,
                                    ifelse(x < 15,
                                           -2+4 * sin(x) ,
                                           -1+ (3 * x) - 0.15 * x ^ 2 ))}
  
  data_real_line <- data.frame(x = x, fun_x = y)
  
  
  z <- data$x 
  y <- data$y
  a <- min(z)
  b <- max(z) 
  m <- 40
  l <- 3 
  d <- m + l - 1
  lambda <- 0
  
  
  Z <- CreateBasis(z, a, b, m, l)
  weighted_Z <- CreateWeightedPenalizedBasis(Z, y)
  
  f_hat <- spline_predict(weighted_Z)
  
  lambda <- 20
  PLS_Z <- CreateWeightedPenalizedBasis(Z, data$y, lambda) 
  
  
  
  B_est <- apply(weighted_Z, 1, sum) # B spline mu hat
  P_est <- apply(PLS_Z, 1, sum) # P spline mu hat
  
  
  
  
  lines(x, P_est, type = "l", col = "blue", lwd = 2)
  lines(x, B_est, type = "l", col = "forestgreen", lwd = 2)
  
  
  lines(data_real_line$x, data_real_line$fun_x, col = "red", lwd = 2)
  
  
  
  
}

par(mfrow = c(1,1))


#############################
#---------------------- count = 1 ----

data <- SimulateData(1,1000)
plot(data)

x <- data$x

y <- sin(0.4*x) + 0.2*x 

data_real_line <- data.frame(x = x, fun_x = y)

lines(data_real_line$x, data_real_line$fun_x, col = "red", lwd = 2)


#---------------------- count = 2 ----

data <- SimulateData(2,2000)
plot(data)

x <- data$x

y <- ifelse(x < 12,
            0.1*(x-7)^(2)+3 + rnorm(length(x), sd = 1, mean = 0),
            sin(x)+0.5*x + rnorm(length(x), sd = 1.2, mean = 0))
plot(x,y)

y <- ifelse(x < 12,
            0.1*(x-7)^(2)+3,
            sin(x)+0.5*x)

data_real_line <- data.frame(x = x, fun_x = y)

lines(data_real_line$x, data_real_line$fun_x, col = "red", lwd = 2)

#---------------------- count = 5 ----

data <- SimulateData(5,500)

x <- data$x

y <-  -0.02*x^2 + 40*sin(0.2*x) + 0.2*x + rnorm(length(x), sd = sin(0.6*x) + 20, mean = 0)
plot(x,y)
y <-  -0.02*x^2 + 40*sin(0.2*x) + 0.2*x
data_real_line <- data.frame(x = x, fun_x = y)

lines(data_real_line$x, data_real_line$fun_x, col = "red", lwd = 2)

#---------------------- count = 7 ----

data <- SimulateData(7,600)
plot(data)

x <- data$x
y <- ifelse(x<15,
            3+45*cos(0.78*x),
            exp(0.22*x) )

data_real_line <- data.frame(x = x, fun_x = y)

lines(data_real_line$x, data_real_line$fun_x, col = "red", lwd = 2)
  
#---------------------- count = 8 ----

data <- SimulateData(8,600)
plot(data)

x <- data$x
  
y <- ifelse(x > 14, 2+10 * cos(0.5 * x) + 230 ,
       ifelse(x < 5, (5 * x) - 0.5 * x ^ 2 + 25 ,
                                   x ^2 + x*2.5)) 

data_real_line <- data.frame(x = x, fun_x = y)
  
lines(data_real_line$x, data_real_line$fun_x, col = "red", lwd = 2)
  
#---------------------- count = 9 ----
  
data <- SimulateData(9,600)
plot(data)

x <- data$x

y <- ifelse(x < 5, -3 * (x) + 0.5 * x ^ 2 - 3.5,
       ifelse(x < 15, -2+4 * sin(x) ,
                      -1+ (3 * x) - 0.15 * x ^ 2))

data_real_line <- data.frame(x = x, fun_x = y)

lines(data_real_line$x, data_real_line$fun_x, col = "red", lwd = 2)

#############################
