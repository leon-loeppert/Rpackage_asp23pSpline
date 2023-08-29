source("./R/Data/Generate_Data.R")


#----------------------
## Plot the datapoints : ----
par(mfrow = c(3, 3))

for (func in 1:9) {
data <- GenerateData( n = 500, randomness = TRUE)
plot(data)
}

par(mfrow = c(1, 1))

#############################
#----------------------
## Plot data : ----
## with real vs. estimated P- and B-spline
## 9 data samples in one plot


par(mfrow = c(1,1)) # # one plot per function
par(mfrow = c(1, 3)) # 9 in one plot


for (func in 1:3) {
  data <- GenerateData(500, randomness = TRUE)
  plot(data, col = "grey")
  z <- data$x
  y <- data$y
  
  param_list <- attributes(data)$parameters
  
  DGP_values <- GenerateData(x = z, randomness = FALSE, param_list = param_list)
  colnames(DGP_values) <- c("x", "fx")

  # B-Spline
  B_estimation <- EstimateSplines(x = z, y, spline_type = "B")
  B_mu <- fitted(B_estimation)$location
  
  # P-Spline
  P_estimation <- 
    EstimateSplines(
      x = z, y, spline_type = "P",
      outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-5, 
      maxit_outer = 20, maxit_inner_mu = 20, maxit_inner_sigma = 100,
      lambda_criterion = "GAIC",
      max_lambda_mu = 100, max_lambda_sigma = 1e5, 
      lambda_optim_step = 0.5
     )

  P_mu <- fitted(P_estimation)$location
  
  # Real-Function
  lines(z, B_mu, type = "l", col = "dodgerblue2", lwd = 2)
  lines(z, P_mu, type = "l", col = "red", lwd = 2)

  lines(DGP_values$x, DGP_values$fx, col = "black", lwd = 2)

  
}

par(mfrow = c(1,1))
