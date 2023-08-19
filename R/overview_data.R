source("./R/Simulate_Data.R")


#@ WICHTIG: zusammengesetzte Funktionen müssen so konstruiert sein, dass sie an ihren cuttof points differenzierbar sind
#@ d.h. keine Sprünge! Das betrifft vor allem Funktionen 7,8 und 9. Das fällt in den Punkten nicht auf, aber in den Funktionswerten sieht man das.

#@ Hab hier alles angepasst auf den aktuellen Stand. Durchlaufen dauert etwas, aber funktioniert. :)




#----------------------
## Plot the datapoints : ----
par(mfrow = c(3, 3))

for (func in 1:9) {
dat <- GenerateData(func, n = 500, randomness = TRUE)
plot(dat)
}

par(mfrow = c(1, 1))

#############################
#----------------------
## Plot data : ----
## with real vs. estimated P- and B-spline
## 9 data samples in one plot


par(mfrow = c(1,1)) # # one plot per function
par(mfrow = c(3, 3)) # 9 in one plot

func_vec <- c(1, 2, 3, 4, 5, 6, 7, 8, 9) # 2 macht manchmal Probleme

for (func in func_vec) {
  data <- GenerateData(func, 1500, randomness = TRUE)
  plot(data, col = "grey")
  z <- data$x
  
  DGP_values <- GenerateData(func, x = z, randomness = FALSE)
  colnames(DGP_values) <- c("x", "fx")
  
  #@ Das hier wird irgendwann durch final function ersetzt

  y <- data$y
  a <- min(z)
  b <- max(z) 
  m <- 40
  l <- 3 
  d <- m + l - 1
  lambda <- 0
  
  # B-Spline
  Z <- CreateBasis(z, a, b, m, l)
  estimation_B <- EstimateBSpline(Z, y)
  f_hat_B <- PredictSpline(estimation_B, type = "location")
  
  # P-Spline
  optimization_results <- Optimize_pSpline(Z = Z, y = y, method = "BFGS", criterion = "AIC")
  optimal_lambda <- optimization_results$lambda
  
  f_hat_P <- optimization_results$spline$f_hat
  
  # Real-Function
  lines(z, f_hat_B, type = "l", col = "dodgerblue2", lwd = 2)
  lines(z, f_hat_P, type = "l", col = "red", lwd = 2)

  lines(DGP_values$x, DGP_values$fx, col = "black", lwd = 2)

  
}
