###################
# Simulation Study
###################

source("./R/Helper_Functions.R")
source("./R/Simulate_Data.R")
source("./R/Create_Basis_Functions.R")
source("./R/Estimate_BSpline.R")
source("./R/Estimate_PSpline.R")
source("./R/Optimization_Lambda.R")

# Simulation study code ----
RunSimulationStudy <- 
  function(m, l, d, n_vec, simulation_runs, func_vec, study_B = TRUE, study_P = TRUE) {
    
    start_time <- Sys.time()
    time_elapsed <- NA
    for(func in func_vec) { #@ hier am Ende eine Fkt., bei dem man nur Parameter variiert, keine 9 unterschieidlichen Funktionen 
      #@ (siehe ADEMP design): sonst keine Vergleichbarkeit der Kennzahlen
      if(is.na(time_elapsed)) {message("Starting simulation study...\n\n")}
      
      message("##################")
      message(paste("Function", func, "of", length(func_vec)))
      message("##################")
      
      metrics <- 
        data.frame(
          n = numeric(0)
        )
      
      if(study_B){
        metrics$bias_B = numeric(0)
        metrics$esd_B = numeric(0)
        metrics$mse_B = numeric(0)
      }
      if(study_P){
        metrics$bias_P = numeric(0)
        metrics$esd_P = numeric(0)
        metrics$mse_P = numeric(0)
      }
      if(ncol(metrics) == 1) {stop("One of \"study_B\" or \"study_P\" must be TRUE.")}
      
      metrics_names <- colnames(metrics)
      
      for(n in n_vec) {
        
        time_elapsed <- Sys.time() - start_time
        time_elapsed_seconds <- round(as.numeric(time_elapsed, unit = "secs") %% 60)
        time_elapsed_minutes <- floor(as.numeric(time_elapsed, unit = "mins"))
        
        message(paste0("\n Time elapsed: [", time_elapsed_minutes, "m ", time_elapsed_seconds, "s]"))
        message(paste(" Function", func, "of", length(func_vec)))
        message(paste(" Now running with", n, "obervations of n-vector", paste(n_vec, collapse = ", ")))
        
        if(study_B) {
          bias_B <- 0
          esd_B <- 0
          mse_B <- 0
        }
        
        if(study_P) {
          bias_P <- 0
          esd_P <- 0
          mse_P <- 0 
        }
        
        for(sim_run in 1:simulation_runs) {
          
          message(paste("  Simulation run", sim_run, "of", simulation_runs))
          
          data <- GenerateData(func, n)
          z <- data$x 
          y <- data$y
          
          a <- min(z)
          b <- max(z)
          
          Z <- CreateBasis(z, a, b, m, l)
          
          if(study_B) {
            # Estimate B-Spline mu
            estimation_B <- EstimateBSpline(Z, y) 
            f_hat_B <- PredictSpline(estimation_B, type = "location") 
            
            # Bias
            bias_B <- bias_B + mean(f_hat_B - y)
            # Empirical Standard Deviation
            esd_B <- esd_B + sqrt(1/(n-1)*sum((f_hat_B - y))^2)
            # MSE
            mse_B <- mse_B + 1/n * sum(f_hat_B - y)^2
            
          }
          
          if(study_P) {
            # Estimate P-Spline mu
            optimization_results <- Optimize_pSpline(Z = Z, y = y, 
                                                     method = "BFGS", criterion = "AIC", 
                                                     maxit = 500, trace = FALSE)
            optimal_lambda <- optimization_results$lambda
            PLS_Z <- optimization_results$spline$PLS_Z # Weighted Penalized Basis Matrix for optimal lambda
            f_hat_P <- optimization_results$spline$f_hat # P-Spline mu (predictions) for optimal lambda
            
            # Bias
            bias_P <- bias_P + mean(f_hat_P - y)
            # Empirical Standard Deviation
            esd_P <- esd_P + sqrt(1/(n-1)*sum((f_hat_P - y))^2)
            # MSE
            mse_P <- mse_P + 1/n * sum(f_hat_P - y)^2
          }
        }
        
        metrics_B <- NULL
        metrics_P <- NULL
        
        if(study_B) {
          bias_B <- mean(bias_B)
          esd_B <- mean(esd_B)
          mse_B <- mean(mse_B)
          
          metrics_B <- c(bias_B, esd_B, mse_B)
        }
        
        if(study_P){
          bias_P <- mean(bias_P)
          esd_P <- mean(esd_P)
          mse_P <- mean(mse_P)
          
          metrics_P <- c(bias_P, esd_P, mse_P)
        }
        
        
        newrow <- c(n, metrics_B, metrics_P)
        metrics <- rbind(metrics, newrow)
        
      }
      
      colnames(metrics) <- metrics_names
      assign(
        paste0("metrics_func", func),
        metrics,
        envir = .GlobalEnv
      )
      
      message("\n")
    }
    message("##################################")
    message("\nSimulation study complete...")
    message("##################################")
    
    time_elapsed <- Sys.time() - start_time
    time_elapsed_seconds <- round(as.numeric(time_elapsed, unit = "secs") %% 60)
    time_elapsed_minutes <- floor(as.numeric(time_elapsed, unit = "mins"))
    message(paste0("Total time elapsed: [", time_elapsed_minutes, "m ", time_elapsed_seconds, "s]"))
    
    message("##################################")
  }


# Initialize simulation study ----

  ## Study parameters 
n_vec <- c(50, 100, 200, 300, 500)
simulation_runs <- 30
func_vec <- c(1, 2, 3, 4, 5)
study_B <- TRUE
study_P <- TRUE


  ## Spline parameters 
m <- 40
l <- 3 
d <- m + l - 1


# Run simulation study ----
RunSimulationStudy(m, l, d, n_vec, simulation_runs, func_vec, study_B, study_P)

          # Falls doch mal error kommen sollte: Idee: bei error noch mal neue Daten generieren.

# Plotting metrics value (y-axis) over different n (x- axis) (One plot per metric)----

