####################
# Simulation Study
####################

# Load package
library(asp23pSpline)

# Simulation study code ----

#' RunSimulationStudy
#'
#' simulates different scenarios. RunSimulationStudy function performs a simulation study to evaluate our spline estimation algorithm.
#' It iterates through various combinations of parameters for a given DGP and data sizes to assess the performance
#' of our B-Spline and P-Spline estimation method.
#'
#' @param m Number of knots
#' @param l Degree of the basis functions
#' @param d Number of basis functions
#' @param n_vec Vector of sample sizes for the simulation study.
#' @param n_sim The number of simulation runs per scenario
#' @param n_functions The total number of simulated functions to evaluate
#' @param study_B Boolean if the B-Spline should be looked at with the simulation run
#' @param study_P Boolean if the P-Spline should be looked at with the simulation run
RunSimulationStudy <- 
  function(m, l, d, n_vec, n_sim, n_functions, study_B = TRUE, study_P = TRUE) {

    # Record start time for the simulation study
    start_time <- Sys.time()
    time_elapsed <- NA
    
    # Input validation
    if(!(study_B | study_P)) {stop("One of \"study_B\" or \"study_P\" must be TRUE.")}
    
    # Functions for calculating real values of mu and sigma:
    RealMu <-
      function(x, param_list) {
        list2env(param_list, envir = environment())
        mu <- a * x * sin(b * x) + c * x + d
        return(mu)
      }
    RealSigma <- 
      function(x, param_list) {
        list2env(param_list, envir = environment())
        sigma <- exp(e * cos(f * (x - g)) + h)
        return(sigma)
      }
    
    # Initialize a empty data frame to store metrics
    empty_metrics <- 
      data.frame(
        n = numeric(0)
      )
    if(study_B){
      empty_metrics$avg_bias_B_mu = numeric(0)
      empty_metrics$avg_bias_B_mu_SE = numeric(0)
      empty_metrics$avg_esd_B_mu = numeric(0)
      empty_metrics$avg_esd_B_mu_SE = numeric(0)
      empty_metrics$avg_mse_B_mu = numeric(0)
      empty_metrics$avg_mse_B_mu_SE = numeric(0)
      empty_metrics$avg_bias_B_sigma = numeric(0)
      empty_metrics$avg_bias_B_sigma_SE = numeric(0)
      empty_metrics$avg_esd_B_sigma = numeric(0)
      empty_metrics$avg_esd_B_sigma_SE = numeric(0)
      empty_metrics$avg_mse_B_sigma = numeric(0)
      empty_metrics$avg_mse_B_sigma_SE = numeric(0)
    }
    if(study_P){
      empty_metrics$avg_bias_P_mu = numeric(0)
      empty_metrics$avg_bias_P_mu_SE = numeric(0)
      empty_metrics$avg_esd_P_mu = numeric(0)
      empty_metrics$avg_esd_P_mu_SE = numeric(0)
      empty_metrics$avg_mse_P_mu = numeric(0)
      empty_metrics$avg_mse_P_mu_SE = numeric(0)
      empty_metrics$avg_bias_P_sigma = numeric(0)
      empty_metrics$avg_bias_P_sigma_SE = numeric(0)
      empty_metrics$avg_esd_P_sigma = numeric(0)
      empty_metrics$avg_esd_P_sigma_SE = numeric(0)
      empty_metrics$avg_mse_P_sigma = numeric(0)
      empty_metrics$avg_mse_P_sigma_SE = numeric(0)
    }
    
    metrics_names <- colnames(empty_metrics)
    
    # Iterate through different randomly generated functions to evaluate
    for(func in 1:n_functions) { 

      if(is.na(time_elapsed)) {message("Starting simulation study...\n\n")}
      
      message("######################")
      message(paste("Function", func, "of", n_functions))
      message("----------------------")
      
      # Initialize new empty metrics
      metrics <- empty_metrics
      
      # Generate a set of random function parameters
      param_list <- asp23pSpline:::GenerateParameter()
      
      message(paste("Generated Parameters:"))
      message(paste("Location:"))
      message(paste0("  a: ", round(param_list$a, 2),
                     ", b: ", round(param_list$b, 2),
                     ", c: ", round(param_list$c, 2),
                     ", d: ", round(param_list$d, 2)
                     )
      )
      message(paste("Scale:"))
      message(paste0("  e: ", round(param_list$e, 2),
                     ", f: ", round(param_list$f, 2),
                     ", g: ", round(param_list$g, 2),
                     ", h: ", round(param_list$h, 2)
                    )
      )
              
      message("######################")
      
      m_init <- m
      
      # Iterate through different sample sizes per function
      for(n in n_vec) {
        
        # Calculate time elapsed
        time_elapsed <- Sys.time() - start_time
        time_elapsed_seconds <- round(as.numeric(time_elapsed, unit = "secs") %% 60)
        time_elapsed_minutes <- floor(as.numeric(time_elapsed, unit = "mins"))
        
        message(paste0(" Time elapsed: [", time_elapsed_minutes, "m ", time_elapsed_seconds, "s]\n"))
        message(paste(" Function", func, "of", n_functions))
        message(paste(" Now running with", n, "obervations of n-vector", paste(n_vec, collapse = ", ")))
        
        # Initialize vector z with equidistant data points to analyze estimated and real value at given datapoints for x
        z <- seq(0, 25, length.out = n) # we stay with the interval [0, 25] throughout the whole simulation study
        
        # Initialize metrics
        metrics_B <- NULL
        metrics_P <- NULL
        
        if(study_B) {
          matrix_B_mu_hat <- matrix(NA, nrow = n, ncol = n_sim)
          matrix_B_sigma_hat <- matrix(NA, nrow = n, ncol = n_sim)
        }
        
        if(study_P) {
          matrix_P_mu_hat <- matrix(NA, nrow = n, ncol = n_sim)
          matrix_P_sigma_hat <- matrix(NA, nrow = n, ncol = n_sim)
        }
        
        # Get DGP function values vector and mean
        real_mu <- 
          RealMu(z, param_list)
        real_sigma <- 
          RealSigma(z, param_list)
        
        mean_real_mu <- mean(real_mu)
        mean_real_sigma <- mean(real_sigma)
        
        # Run predefined number of simulation runs per function and n value
        sim_run <- 1
        while(sim_run <= n_sim) {
          message(paste("  Simulation run", sim_run, "of", n_sim))
          
          # Generate data
          data <- GenerateData(x = z, param_list = param_list)
          y <- data$y
          
          # Every run initialize m with the choosen number of knots from the user
          m <- m_init
          
          # Estimate B-Spline ----
          if(study_B) {
            B_estimation <- 
              try({EstimateSplines(x = z, y = y, 
                                   knots = m, degree = l,
                                   quantile_based = FALSE,
                                   spline_type = "B")},
                  silent = TRUE)
            
            # Rerun current simulation run on numerical computation error 
            if(inherits(B_estimation, "try-error")) { 
              message("  Computational error (singularity) in simulation run ", sim_run, ".", " Simulating new data.")
              next 
            }
          }
            
          # Estimate P-Spline ----
          if(study_P) {
              
            # Decide which initialization to choose. 
            # If already estimated B-Spline these results can be taken to avoid unnecessary recalculations.
            if(study_B) {
              init_method <- "estimation_result" # Such that it will take the same B-Spline data
              estimation_result <- B_estimation
              m <- estimation_result$basis_matrix$knots$m
            } else {
              init_metod <- "lmls"
              estimation_result <- NULL
            }
            
            P_estimation <-
              try({
                EstimateSplines(
                  z, y, 
                  knots = m, degree = l,
                  quantile_based = FALSE,
                  spline_type = "P", 
                  init_method = init_method,
                  estimation_result = estimation_result,
                  lambda_criterion = "GAIC",
                  trace = FALSE
                )
              }, silent = TRUE)
            
            # Rerun current simulation run on numerical computation error 
            if(inherits(P_estimation, "try-error")) { 
              message("  Computational error (singularity) in simulation run ", sim_run, ".", " Simulating new data.")
              next
            }
          }
          # If succesful continue:
            
          # Save estimates for mu and sigma and append them to matrices
          if(study_B) {
            # Mu
            matrix_B_mu_hat[, sim_run] <- B_estimation$fitted$location
            # Sigma
            matrix_B_sigma_hat[, sim_run] <- B_estimation$fitted$scale
          }
            
          if(study_P) {
            # Mu
            matrix_P_mu_hat[, sim_run] <- P_estimation$fitted$location
            # Sigma
            matrix_P_sigma_hat[, sim_run] <- P_estimation$fitted$scale
          }  
          
          # Next simulation run (per function and n)
          sim_run <- sim_run + 1
        }
        
        # Calculate metrics for B-Spline ----
        if(study_B) {
          # Bias vector for mu and sigma
          bias_B_mu <- rowMeans(matrix_B_mu_hat) - real_mu
          bias_B_sigma <- rowMeans(matrix_B_sigma_hat) - real_sigma
          
          # Calculate mean bias over all components of mu and sigma as well as Monte Carlo SE
          avg_bias_B_mu <- mean(bias_B_mu)
          avg_bias_B_sigma <- mean(bias_B_sigma)
          
          avg_bias_B_mu_SE <- sqrt(1/(n*(n-n_sim))*sum(bias_B_mu - avg_bias_B_mu)^2)
          avg_bias_B_sigma_SE <- sqrt(1/(n*(n-n_sim))*sum(bias_B_sigma - avg_bias_B_sigma)^2)
          
          
          # Empirical Standard Deviation vector for estimates of mu and sigma
          esd_B_mu <- sqrt(1/(n_sim) * rowSums((matrix_B_mu_hat - mean_real_mu)^2))
          esd_B_sigma <- sqrt(1/(n_sim) * rowSums((matrix_B_sigma_hat - mean_real_sigma)^2))
          
          # Calculate mean ESD over all components of mu and sigma as well as Monte Carlo SE
          avg_esd_B_mu <- mean(esd_B_mu)
          avg_esd_B_sigma <- mean(esd_B_sigma)
          
          avg_esd_B_mu_SE <- avg_esd_B_mu/sqrt(2*(n - n_sim))
          avg_esd_B_sigma_SE <- avg_esd_B_sigma/sqrt(2*(n - n_sim))
          
          
          # MSE vector for mu and sigma
          mse_B_mu <- rowMeans((matrix_B_mu_hat - real_mu)^2)
          mse_B_sigma <- rowMeans((matrix_B_sigma_hat - real_sigma)^2)
          
          # Calculate mean MSE over all components of mu and sigma as well as Monte Carlo SE
          avg_mse_B_mu <- mean(mse_B_mu)
          avg_mse_B_sigma <- mean(mse_B_sigma)
          
          avg_mse_B_mu_SE <- sqrt(1/(n * (n - n_sim)) * sum((mse_B_mu - avg_mse_B_mu)^2))
          avg_mse_B_sigma_SE <- sqrt(1/(n * (n - n_sim)) * sum((mse_B_sigma - avg_mse_B_sigma)^2)) 
          
          # Save as vector
          metrics_B <- c(avg_bias_B_mu, avg_bias_B_mu_SE,
                         avg_esd_B_mu, avg_esd_B_mu_SE,
                         avg_mse_B_mu, avg_mse_B_mu_SE,
                         avg_bias_B_sigma, avg_bias_B_sigma_SE,
                         avg_esd_B_sigma, avg_esd_B_sigma_SE,
                         avg_mse_B_sigma, avg_mse_B_sigma_SE)
        }
        
        # Calculate metrics for P-Spline ----
        if(study_P) {
          # Bias vector for mu and sigma
          bias_P_mu <- rowMeans(matrix_P_mu_hat) - real_mu
          bias_P_sigma <- rowMeans(matrix_P_sigma_hat) - real_sigma
          
          # Calculate mean bias over all components of mu and sigma as well as Monte Carlo SE
          avg_bias_P_mu <- mean(bias_P_mu)
          avg_bias_P_sigma <- mean(bias_P_sigma)
          
          avg_bias_P_mu_SE <- sqrt(1/(n*(n-n_sim))*sum(bias_P_mu - avg_bias_P_mu)^2)
          avg_bias_P_sigma_SE <- sqrt(1/(n*(n-n_sim))*sum(bias_P_sigma - avg_bias_P_sigma)^2)
          
          
          # Empirical Standard Deviation vector for estimates of mu and sigma
          esd_P_mu <- sqrt(1/(n_sim) * rowSums((matrix_P_mu_hat - mean_real_mu)^2))
          esd_P_sigma <- sqrt(1/(n_sim) * rowSums((matrix_P_sigma_hat - mean_real_sigma)^2))
          
          # Calculate mean ESD over all components of mu and sigma as well as Monte Carlo SE
          avg_esd_P_mu <- mean(esd_P_mu)
          avg_esd_P_sigma <- mean(esd_P_sigma)
          
          avg_esd_P_mu_SE <- avg_esd_P_mu/sqrt(2*(n - n_sim))
          avg_esd_P_sigma_SE <- avg_esd_P_sigma/sqrt(2*(n - n_sim))
          
          
          # MSE vector for mu and sigma
          mse_P_mu <- rowMeans((matrix_P_mu_hat - real_mu)^2)
          mse_P_sigma <- rowMeans((matrix_P_sigma_hat - real_sigma)^2)
          
          # Calculate mean MSE over all components of mu and sigma as well as Monte Carlo SE
          avg_mse_P_mu <- mean(mse_P_mu)
          avg_mse_P_sigma <- mean(mse_P_sigma)
          
          avg_mse_P_mu_SE <- sqrt(1/(n * (n - n_sim)) * sum((mse_P_mu - avg_mse_P_mu)^2))
          avg_mse_P_sigma_SE <- sqrt(1/(n * (n - n_sim)) * sum((mse_P_sigma - avg_mse_P_sigma)^2)) 
          
          # Save as vector
          metrics_P <- c(avg_bias_P_mu, avg_bias_P_mu_SE,
                         avg_esd_P_mu, avg_esd_P_mu_SE,
                         avg_mse_P_mu, avg_mse_P_mu_SE,
                         avg_bias_P_sigma, avg_bias_P_sigma_SE,
                         avg_esd_P_sigma, avg_esd_P_sigma_SE,
                         avg_mse_P_sigma, avg_mse_P_sigma_SE)
        }
        
        # Append mean metrics to metrics data frame per function
        newrow <- c(n, metrics_B, metrics_P)
        metrics <- rbind(metrics, newrow)
        
      }
      
      # Store simulation parameters and results in attributes of metrics data frame
      attr(metrics, "DGP_parameters") <- param_list
      attr(metrics, "sim_runs") <- n_sim
      attr(metrics, "n_vec") <- n_vec
      
      colnames(metrics) <- metrics_names
      # Assign metrics data frame to global environment
      assign(
        paste0("metrics_func", func),
        metrics,
        envir = .GlobalEnv
      )
      
      message("\n")
    }
    message("##################################")
    message("Simulation study complete...")

    # Calculate and display total time elapsed
    time_elapsed <- Sys.time() - start_time
    time_elapsed_seconds <- round(as.numeric(time_elapsed, unit = "secs") %% 60)
    time_elapsed_minutes <- floor(as.numeric(time_elapsed, unit = "mins"))
    message(paste0("Total time elapsed: [", time_elapsed_minutes, "m ", time_elapsed_seconds, "s]"))
    
    message("##################################")
  }
