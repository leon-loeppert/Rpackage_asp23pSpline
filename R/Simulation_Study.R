###################
# Simulation Study
###################

source("./R/Helper_Functions.R")
source("./R/Simulate_Data.R")
source("./R/Create_Basis_Functions.R")
source("./R/Estimate_BSpline.R")
source("./R/Estimate_PSpline.R")
source("./R/Optimization_Lambda.R")


# Initialize simulation study ----

  ## Study parameters 
n_vec <- c(50, 100, 200, 300, 500)
simulation_runs <- 30
func_vec <- c(1, 2, 3, 4, 5, 6)

  ## Spline parameters 
m <- 40
l <- 3 
d <- m + l - 1


# Running Simulation study ----

start_time <- Sys.time()
time_elapsed <- NA
for(func in func_vec) { #@ hier am Ende eine Fkt., bei dem man nur Parameter variiert, keine 9 unterschieidlichen Funktionen 
                   #@ (siehe ADEMP design): sonst keine Vergleichbarkeit der Kennzahlen
  
  if(is.na(time_elapsed)) {message("Starting simulation study...\n\n")}

  time_elapsed <- Sys.time() - start_time
  time_elapsed_seconds <- round(as.numeric(time_elapsed, unit = "secs") %% 60)
  time_elapsed_minutes <- floor(as.numeric(time_elapsed, unit = "mins"))
  if(round(time_elapsed_seconds) != 0) {message(paste0("Time elapsed: [", time_elapsed_minutes, "m ", time_elapsed_seconds, "s]"))}
  message(paste("Function", func, "of", length(func_vec)))
  
  metrics <- 
  data.frame(
    n = numeric(0),
    bias_B = numeric(0),
    bias_P = numeric(0),
    esd_B = numeric(0),
    esd_P = numeric(0),
    mse_B = numeric(0),
    mse_P = numeric(0)
  )
  
  for(n in n_vec) {

    time_elapsed <- Sys.time() - start_time
    time_elapsed_seconds <- round(as.numeric(time_elapsed, unit = "secs") %% 60)
    time_elapsed_minutes <- floor(as.numeric(time_elapsed, unit = "mins"))
    
    message(paste0("\n Time elapsed: [", time_elapsed_minutes, "m ", time_elapsed_seconds, "s]"))
    message(paste(" Now running with", n, "obervations of n-vector", paste(n_vec, collapse = ", ")))
    
    bias_B <- 0
    bias_P <- 0
    esd_B <- 0
    esd_P <- 0
    mse_B <- 0
    mse_P <- 0
    
    for(sim_run in 1:simulation_runs) {
      
      message(paste("  Simulation run", sim_run, "of", simulation_runs))
      
      data <- GenerateData(func, n)
      z <- data$x 
      y <- data$y
      
      a <- min(z)
      b <- max(z)
      
      # Estimate B-Spline mu (#@ am Ende nur p-Spline?)
      Z <- CreateBasis(z, a, b, m, l)
      estimation_B <- EstimateBSpline(Z, y) 
      f_hat_B <- PredictSpline(estimation_B, type = "location")
      
      # Estimate P-Spline mu
      optimization_results <- Optimize_pSpline(Z = Z, y = y, 
                                               method = "BFGS", criterion = "AIC", 
                                               maxit = 500, trace = FALSE)
      optimal_lambda <- optimization_results$lambda
      PLS_Z <- optimization_results$spline$PLS_Z # Weighted Penalized Basis Matrix for optimal lambda
      f_hat_P <- optimization_results$spline$f_hat # P-Spline mu (predictions) for optimal lambda
      
      # Bias
      bias_B <- bias_B + mean(f_hat_B - y)
      bias_P <- bias_P + mean(f_hat_P - y)
      # Empirical Standard Deviation
      esd_B <- esd_B + sqrt(1/(n-1)*sum((f_hat_B - y))^2)
      esd_P <- esd_P + sqrt(1/(n-1)*sum((f_hat_P - y))^2)
      # MSE
      mse_B <- mse_B + 1/n * sum(f_hat_B - y)^2
      mse_P <- mse_P + 1/n * sum(f_hat_P - y)^2
      
    }
    
    bias_B <- mean(bias_B)
    bias_P <- mean(bias_P)
    esd_B <- mean(esd_B)
    esd_P <- mean(esd_P)
    mse_B <- mean(mse_B)
    mse_P <- mean(mse_P)
    
    newrow <- c(n, bias_B, bias_P, esd_B, esd_P, mse_B, mse_P)
    metrics <- rbind(metrics, newrow)
    
  }
  
  assign(
    paste0("metrics_func", func),
    metrics
  )
  
  message("\n")
}

message("\n Simulation study complete...")

time_elapsed <- Sys.time() - start_time
time_elapsed_seconds <- round(as.numeric(time_elapsed, unit = "secs") %% 60)
time_elapsed_minutes <- floor(as.numeric(time_elapsed, unit = "mins"))
message(paste0("Total time elapsed: [", time_elapsed_minutes, "m ", time_elapsed_seconds, "s]"))


# Plotting metrics value (y-axis) over different n (x- axis) (One plot per metric)----

