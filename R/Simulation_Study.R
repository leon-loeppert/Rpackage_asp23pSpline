# Simulationsstudie

count <- 6
data <- SimulateData(count, 500)
x <- data$x
#n <- length(data$x)


# Real underlying functions ----
if(count == 1) { real <- sin(0.4*x) + 0.2*x  }
if(count == 2) { real <- ifelse(x < 12, 0.1*(x-7)^(2)+3, sin(x)+0.5*x)}
if(count == 3) { real <- 12 *sin(0.15* x)+0.3* x }
if(count == 4) { real <- 10* cos(0.3 *x)+34}
if(count == 5) { real <- -0.02*x^2 + 40*sin(0.2*x) + 0.2*x }
if(count == 6) { real <- cos(0.4*x)  }
if(count == 7) { real <- ifelse(x<15, 3+45*cos(0.78*x), exp(0.22*x) )}
if(count == 8) { real <- ifelse(x > 14, 2+10 * cos(0.5 * x) + 230,
                             ifelse(x < 5, 
                                    (5 * x) - 0.5 * x ^ 2 + 25,
                                    x ^2 + x*2.5 ))}
if(count >= 9) { real <- ifelse(x < 5, -3 * (x) + 0.5 * x ^ 2 - 3.5 ,
                                  ifelse(x < 15,
                                         -2+4 * sin(x) ,
                                         -1+ (3 * x) - 0.15 * x ^ 2 ))}
#----------------------

z <- data$x 
y <- data$y
a <- min(z)
b <- max(z) 
m <- 40
l <- 3 
d <- m + l - 1


Z <- CreateBasis(z, a, b, m, l)
weighted_Z <- CreateWeightedPenalizedBasis(Z, y)

f_hat <- spline_predict(weighted_Z)

lambda <- 20
PLS_Z <- CreateWeightedPenalizedBasis(Z, data$y, lambda) 



B_est <- apply(weighted_Z, 1, sum) # B spline mu hat
P_est <- apply(PLS_Z, 1, sum) # P spline mu hat


#plot(data)
#lines(x, P_est, type = "l", col = "forestgreen", lwd = 2)
#lines(x, real, type = "l", col = "red", lwd = 2)


#######################
# Plot the estimated and real function
#######################

estimated_data <- data.frame(x, P_est)
real_function_data <- data.frame(x,real)

PlotEstimatedRealSpline(data,estimated_data,real_function_data)

#######################
# Plot the estimated and real function in one plot
#######################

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


#######################
# Check the estimation
#######################

estimation_check_df <- data.frame(count = c(1,2,3,4,5,6,7,8,9), 
#           functions = c("sin(0.4*x) + 0.2*x",
#                         "ifelse(x < 12, 0.1*(x-7)^(2)+3, sin(x)+0.5*x)",
#                         "12 *sin(0.15* x)+0.3* x",
#                         "10* cos(0.3 *x)+34",
#                         "-0.02*x^2 + 40*sin(0.2*x) + 0.2*x",
#                         "cos(0.4*x)",
#                         "ifelse(x<15, 3+45*cos(0.78*x), exp(0.22*x) )",
#                         "ifelse(x > 14, 2+10 * cos(0.5 * x) + 230, ifelse(x < 5, (5 * x) - 0.5 * x ^ 2 + 25, x ^2 + x*2.5 ))",
#                         "ifelse(x < 5, -3 * (x) + 0.5 * x ^ 2 - 3.5 , ifelse(x < 15, -2+4 * sin(x), -1+ (3 * x) - 0.15 * x ^ 2 ))"),
                           bias = NA ,
                           esd = NA,
                           msa = NA )

for (count in 1:9) {
  
#----------------------

  data <- SimulateData(count, 500)
  x <- data$x
  #n <- length(data$x)
  
  
  # Real underlying functions
  if(count == 1) { real <- sin(0.4*x) + 0.2*x  }
  if(count == 2) { real <- ifelse(x < 12, 0.1*(x-7)^(2)+3, sin(x)+0.5*x)}
  if(count == 3) { real <- 12 *sin(0.15* x)+0.3* x }
  if(count == 4) { real <- 10* cos(0.3 *x)+34}
  if(count == 5) { real <- -0.02*x^2 + 40*sin(0.2*x) + 0.2*x }
  if(count == 6) { real <- cos(0.4*x)  }
  if(count == 7) { real <- ifelse(x<15, 3+45*cos(0.78*x), exp(0.22*x) )}
  if(count == 8) { real <- ifelse(x > 14, 2+10 * cos(0.5 * x) + 230,
                                  ifelse(x < 5, 
                                         (5 * x) - 0.5 * x ^ 2 + 25,
                                         x ^2 + x*2.5 ))}
  if(count >= 9) { real <- ifelse(x < 5, -3 * (x) + 0.5 * x ^ 2 - 3.5 ,
                                  ifelse(x < 15,
                                         -2+4 * sin(x) ,
                                         -1+ (3 * x) - 0.15 * x ^ 2 ))}
  
  z <- data$x 
  y <- data$y
  a <- min(z)
  b <- max(z) 
  m <- 40
  l <- 3 
  d <- m + l - 1
  
  
  Z <- CreateBasis(z, a, b, m, l)
  weighted_Z <- CreateWeightedPenalizedBasis(Z, y)
  
  f_hat <- spline_predict(weighted_Z)
  
  lambda <- 20
  PLS_Z <- CreateWeightedPenalizedBasis(Z, data$y, lambda) 
  
  
  
  B_est <- apply(weighted_Z, 1, sum) # B spline mu hat
  P_est <- apply(PLS_Z, 1, sum) # P spline mu hat  
  
#----------------------
  
## Bias : ----
bias <- mean(P_est - real)
estimation_check_df$bias[count] <- bias

## Empirical Standard Deviation : ----
esd <- sqrt(1/(n-1)*sum((P_est - real))^2)
estimation_check_df$esd[count] <- esd

## MSA : ----
msa <- 1/n * sum(P_est - real)^2
estimation_check_df$msa[count] <- msa

}

estimation_check_df






