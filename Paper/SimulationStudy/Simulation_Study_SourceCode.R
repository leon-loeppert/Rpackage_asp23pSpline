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
    
    # Create export folder:
    output_time <- format(start_time, "%F_%H%M")
    dirname <- paste0("./Paper/SimulationStudy/MetricsData/result_", output_time, "/")
    dir.create(dirname)
    
    # Functions for calculating real values of mu and sigma:
    RealMu <-
      function(x, params) {
        mu <- asp23pSpline::GenerateData(x = x, params = params, sorted = TRUE, randomness = FALSE)$y
        return(mu)
      }
    RealSigma <- 
      function(x, params) {
        sigma <- asp23pSpline::GenerateData(x = x, params = params, sorted = TRUE, dgp_scale_only = TRUE, randomness = FALSE)$y
        return(sigma)
      }
    
    # Initialize a empty data frame to store metrics
    empty_metrics <- 
      data.frame(
        n = numeric(0)
      )
    if(study_B){
      empty_metrics$avg_bias_B_mu = numeric(0)
      #empty_metrics$avg_bias_B_mu_SE = numeric(0)
      empty_metrics$avg_ese_B_mu = numeric(0)
      #empty_metrics$avg_ese_B_mu_SE = numeric(0)
      empty_metrics$avg_mse_B_mu = numeric(0)
      #empty_metrics$avg_mse_B_mu_SE = numeric(0)
      empty_metrics$avg_bias_B_sigma = numeric(0)
      #empty_metrics$avg_bias_B_sigma_SE = numeric(0)
      empty_metrics$avg_ese_B_sigma = numeric(0)
      #empty_metrics$avg_ese_B_sigma_SE = numeric(0)
      empty_metrics$avg_mse_B_sigma = numeric(0)
      #empty_metrics$avg_mse_B_sigma_SE = numeric(0)
    }
    if(study_P){
      empty_metrics$avg_bias_P_mu = numeric(0)
      #empty_metrics$avg_bias_P_mu_SE = numeric(0)
      empty_metrics$avg_ese_P_mu = numeric(0)
      #empty_metrics$avg_ese_P_mu_SE = numeric(0)
      empty_metrics$avg_mse_P_mu = numeric(0)
      #empty_metrics$avg_mse_P_mu_SE = numeric(0)
      empty_metrics$avg_bias_P_sigma = numeric(0)
      #empty_metrics$avg_bias_P_sigma_SE = numeric(0)
      empty_metrics$avg_ese_P_sigma = numeric(0)
      #empty_metrics$avg_ese_P_sigma_SE = numeric(0)
      empty_metrics$avg_mse_P_sigma = numeric(0)
      #empty_metrics$avg_mse_P_sigma_SE = numeric(0)
    }
    
    metrics_names <- colnames(empty_metrics)
    
    
    # Setting up main simulation function
    run_sim <- function(z, params, m, l) {
      
      while(TRUE) {
        # Generate data
        data <- asp23pSpline::GenerateData(x = z, params = params, sorted = TRUE, randomness = TRUE)
        y <- data$y
        
        # Estimate P-Spline ----
        if(study_P) {
          modelP <-
            try({
              asp23pSpline::EstimateSplines(
                z, y, 
                knots = m, degree = l,
                penalized = TRUE,
                quantile_based = FALSE,
                init_method = "WLS",
                lambda_criterion = "GAIC",
                init_lambda_mu = 0,
                init_lambda_sigma = 0,
                trace = FALSE
              )
            }, silent = TRUE)
          
          # Rerun current simulation run on numerical computation error 
          # Instead of imputing NA, we deal with this by generating new data from the same DGP
          # However, this problem does not really occur in our simulation.
          if(inherits(modelP, "try-error")) { 
            next
          }
          
          # If estimation of P-Spline was run beforehand and number of knots were reduced,
          # due to penalization this the resulting number of knots sets an upper bound for the B-Spline optimization
          m <- modelP$basis_matrix$knots$m
        }

        
        # Estimate B-Spline ----
        if(study_B) {
          modelB <- NA
          while(!inherits(modelB, "SplineEstimation"))
            modelB <- 
              try({asp23pSpline::EstimateSplines(x = z, y = y, 
                                                 penalized = FALSE,
                                                 init_method = "WLS",
                                                 knots = m, degree = l,
                                                 trace = FALSE)},
                  silent = TRUE)
          
          # Rerun current simulation run on numerical computation error 
          # Instead of imputing NA, we deal with this by generating new data from the same DGP
          # However, this problem does not really occur in our simulation.
          if(inherits(modelB, "try-error")) { 
            next 
          }
        }
        
        
        break
      } 
        # Save estimates for mu and sigma and append them to matrices
        if(study_B) {
          # Mu
          B_mu_hat <- modelB$fitted$location
          # Sigma
          B_sigma_hat <- modelB$fitted$scale
        }
        
        if(study_P) {
          # Mu
          P_mu_hat <- modelP$fitted$location
          # Sigma
          P_sigma_hat <- modelP$fitted$scale
        }
        
        output <- cbind(B_mu_hat, B_sigma_hat, P_mu_hat, P_sigma_hat)
        return(output)
      }
      
    
    # Iterate through different randomly generated functions to evaluate
    for(func in 1:n_functions) { 

      if(is.na(time_elapsed)) {message("Starting simulation study...\n\n")}
      
      message("########################################")
      message(paste("Function", func, "of", n_functions))
      message("----------------------")
      
      # Initialize new empty metrics
      metrics <- empty_metrics
      
      # Generate a set of random function parameters; Setting seed for reproducability
      set.seed(func)
      params <- asp23pSpline:::GenerateParameter()
      
      message(paste("Generated Parameters:"))
      message(paste("Location:"))
      message(paste0("  a: ", round(params[1], 2),
                     ", b: ", round(params[2], 2),
                     ", c: ", round(params[3], 2),
                     ", d: ", round(params[4], 2)
                     )
      )
      message(paste("Scale:"))
      message(paste0("  e: ", round(params[5], 2),
                     ", f: ", round(params[6], 2),
                     ", g: ", round(params[7], 2),
                     ", h: ", round(params[8], 2)
                    )
      )
              
      message("########################################\n")
      
      # Iterate through different sample sizes per function
        for(n in n_vec) {
          
          # Calculate time elapsed
          message(paste(" = Function", func, "of", n_functions, "="))
          message(paste0(" Setting number of observations to ", n, " (n-vector: ", paste(n_vec, collapse = ", "), ")."))
          message(paste0(" Starting ", n_sim, " parallelized simulation runs.")) 
          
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
          
          # Get DGP function values vector for mu and sigma
          real_mu <- 
            RealMu(z, params)
          real_sigma <- 
            RealSigma(z, params)
          
          # Run predefined number of simulation runs per function and n value ----
            # Running parallelized runs independent. Seed does not depend on running device (workers) 
          registerDoRNG(func + n)
          results <- foreach(run = 1:n_sim, .combine = "cbind") %dopar% run_sim(z, params, m, l)
          Sys.sleep(5)
          
          # Assign the extracted vector to the appropriate matrix column based on i
          matrix_B_mu_hat <- results[, seq(1, dim(results)[2], by = 4)]
          matrix_B_sigma_hat<-  results[, seq(2, dim(results)[2], by = 4)]
          matrix_P_mu_hat <-  results[, seq(3, dim(results)[2], by = 4)]
          matrix_P_sigma_hat <-  results[, seq(4, dim(results)[2], by = 4)]
          
          
          # Calculate metrics for B-Spline ----
          if(study_B) {
            # Bias vector for mu and sigma
            avg_B_mu <- rowMeans(matrix_B_mu_hat)
            avg_B_sigma <- rowMeans(matrix_B_sigma_hat)
            
            bias_B_mu <- avg_B_mu - real_mu
            bias_B_sigma <- avg_B_sigma - real_sigma
            
            # Calculate mean bias over all components of mu and sigma as well as Monte Carlo SE
              # One component of mu or sigma is one mu_i or sigma_i
              # Since we estimate vectors of parameters it makes sense to aggregate an overall bias over all estimates
            avg_bias_B_mu <- mean(bias_B_mu)
            avg_bias_B_sigma <- mean(bias_B_sigma)
            
            #avg_bias_B_mu_SE <- sqrt(1/(n*(n-n_sim))*sum(bias_B_mu - avg_bias_B_mu)^2)
            #avg_bias_B_sigma_SE <- sqrt(1/(n*(n-n_sim))*sum(bias_B_sigma - avg_bias_B_sigma)^2)
            
            
            # Empirical Standard Error vector for estimates of mu and sigma
            ese_B_mu <- sqrt(1/(n_sim - 1) * rowSums((matrix_B_mu_hat - avg_B_mu)^2))
            ese_B_sigma <- sqrt(1/(n_sim - 1) * rowSums((matrix_B_sigma_hat - avg_B_sigma)^2))
            
            # Calculate mean ESE over all components of mu and sigma as well as Monte Carlo SE
            avg_ese_B_mu <- mean(ese_B_mu)
            avg_ese_B_sigma <- mean(ese_B_sigma)
            
            #avg_ese_B_mu_SE <- avg_ese_B_mu/sqrt(2*(n - n_sim))
            #avg_ese_B_sigma_SE <- avg_ese_B_sigma/sqrt(2*(n - n_sim))
            
            
            # MSE vector for mu and sigma
            mse_B_mu <- rowMeans((matrix_B_mu_hat - real_mu)^2)
            mse_B_sigma <- rowMeans((matrix_B_sigma_hat - real_sigma)^2)
            
            # Calculate mean MSE over all components of mu and sigma as well as Monte Carlo SE
            avg_mse_B_mu <- mean(mse_B_mu)
            avg_mse_B_sigma <- mean(mse_B_sigma)
            
            #avg_mse_B_mu_SE <- sqrt(1/(n * (n - n_sim)) * sum((mse_B_mu - avg_mse_B_mu)^2))
            #avg_mse_B_sigma_SE <- sqrt(1/(n * (n - n_sim)) * sum((mse_B_sigma - avg_mse_B_sigma)^2)) 
            
            # Save as vector
            metrics_B <- c(avg_bias_B_mu, #avg_bias_B_mu_SE,
                           avg_ese_B_mu, #avg_ese_B_mu_SE,
                           avg_mse_B_mu, #avg_mse_B_mu_SE,
                           avg_bias_B_sigma, #avg_bias_B_sigma_SE,
                           avg_ese_B_sigma, #avg_ese_B_sigma_SE,
                           avg_mse_B_sigma#, avg_mse_B_sigma_SE
                           )
          }
          
          # Calculate metrics for P-Spline ----
          if(study_P) {
            # Bias vector for mu and sigma
            avg_P_mu <- rowMeans(matrix_P_mu_hat)
            avg_P_sigma <- rowMeans(matrix_P_sigma_hat)
            
            bias_P_mu <-  avg_P_mu - real_mu
            bias_P_sigma <- avg_P_sigma - real_sigma
            
            # Calculate mean bias over all components of mu and sigma as well as Monte Carlo SE
            avg_bias_P_mu <- mean(bias_P_mu)
            avg_bias_P_sigma <- mean(bias_P_sigma)
            
            #avg_bias_P_mu_SE <- sqrt(1/(n*(n-n_sim))*sum(bias_P_mu - avg_bias_P_mu)^2)
            #avg_bias_P_sigma_SE <- sqrt(1/(n*(n-n_sim))*sum(bias_P_sigma - avg_bias_P_sigma)^2)
            
            
            # Empirical Standard Error vector for estimates of mu and sigma
            ese_P_mu <- sqrt(1/(n_sim - 1) * rowSums((matrix_P_mu_hat - avg_P_mu)^2))
            ese_P_sigma <- sqrt(1/(n_sim - 1) * rowSums((matrix_P_sigma_hat - avg_P_sigma)^2))
            
            # Calculate mean ESE over all components of mu and sigma as well as Monte Carlo SE
            avg_ese_P_mu <- mean(ese_P_mu)
            avg_ese_P_sigma <- mean(ese_P_sigma)
            
            #avg_ese_P_mu_SE <- avg_ese_P_mu/sqrt(2*(n - n_sim))
            #avg_ese_P_sigma_SE <- avg_ese_P_sigma/sqrt(2*(n - n_sim))
            
            
            # MSE vector for mu and sigma
            mse_P_mu <- rowMeans((matrix_P_mu_hat - real_mu)^2)
            mse_P_sigma <- rowMeans((matrix_P_sigma_hat - real_sigma)^2)
            
            # Calculate mean MSE over all components of mu and sigma as well as Monte Carlo SE
            avg_mse_P_mu <- mean(mse_P_mu)
            avg_mse_P_sigma <- mean(mse_P_sigma)
            
            #avg_mse_P_mu_SE <- sqrt(1/(n * (n - n_sim)) * sum((mse_P_mu - avg_mse_P_mu)^2))
            #avg_mse_P_sigma_SE <- sqrt(1/(n * (n - n_sim)) * sum((mse_P_sigma - avg_mse_P_sigma)^2)) 
            
            # Save as vector
            metrics_P <- c(avg_bias_P_mu, #avg_bias_P_mu_SE,
                           avg_ese_P_mu, #avg_ese_P_mu_SE,
                           avg_mse_P_mu, #avg_mse_P_mu_SE,
                           avg_bias_P_sigma, #avg_bias_P_sigma_SE,
                           avg_ese_P_sigma, #avg_ese_P_sigma_SE,
                           avg_mse_P_sigma#, avg_mse_P_sigma_SE
                           )
          }
          
          # Append mean metrics to metrics data frame per function
          newrow <- c(n, metrics_B, metrics_P)
          metrics <- rbind(metrics, newrow)
          
          message(" Done.")
          time_elapsed <- Sys.time() - start_time
          time_elapsed_seconds <- round(as.numeric(time_elapsed, unit = "secs") %% 60)
          time_elapsed_minutes <- floor(as.numeric(time_elapsed, unit = "mins"))
          
          message(paste0(" Time elapsed: [", time_elapsed_minutes, "m ", time_elapsed_seconds, "s]\n"))
          beep(10)
        }
      
      # Store simulation parameters and results in attributes of metrics data frame
      attr(metrics, "DGP_parameters") <- params
      attr(metrics, "sim_runs") <- n_sim
      attr(metrics, "n_vec") <- n_vec
      
      colnames(metrics) <- metrics_names
      
      # Save metrics file in output directory
      output_file <- paste0("metrics_func", func)
      rds_filename <- paste0(dirname, output_file, ".rds")
      saveRDS(metrics, file = rds_filename)
      message("Saved ", output_file, " to ", rds_filename, "\n")
      
      # Remove file to clean RAM
      rm(metrics)
      gc()
      Sys.sleep(5)
      
      ### Assign metrics data frame to global environment
      #assign(
      #  paste0("metrics_func", func),
      #  metrics,
      #  envir = .GlobalEnv
      #)
      beep(1)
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
    
    # Save info txt
    time_new <- format(Sys.time(), "%F_%H%M")
    file_name <- paste0("simulation_info_", time_new, ".txt")
    content <- paste(
      "##############################\n",
      "Simulation run:", format(Sys.time(), "%F_%H%M"), "\n",
      "##############################\n",
      "\n",
      "n vector: ", deparse(n_vec), "\n",
      "simulation runs: ", simulation_runs, "\n",
      "number of functions: ", n_functions, "\n",
      "Study B: ", ifelse(study_B, "yes", "no"), "\n",
      "Study P: ", ifelse(study_P, "yes", "no"), "\n",
      sep = ""
    )
    file_path <- file.path(dirname, file_name)
    cat(content, file = file_path)
    message("Saved info file to:", file_path, "\n")
    
  }
