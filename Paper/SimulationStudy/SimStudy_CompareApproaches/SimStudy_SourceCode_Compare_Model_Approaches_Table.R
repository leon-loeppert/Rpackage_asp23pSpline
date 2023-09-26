RunSimulationStudy_Compare_Approaches <- 
  function(n_vec,
           n_sim,
           functions,
           study_lin = TRUE,
           study_poly2 = TRUE,
           study_poly4 = TRUE,
           study_poly6 = TRUE,
           study_poly12 = TRUE) {
    # Record start time for the simulation study
    start_time <- Sys.time()
    time_elapsed <- NA
    
    
    # Create export folder:
    output_time <- format(start_time, "%F_%H%M")
    dirname <- paste0("./Paper/SimulationStudy/MetricsDataCompareApproach/result_", output_time, "/")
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
    if(study_lin){
      empty_metrics$avg_bias_lin_mu = numeric(0)
      empty_metrics$avg_ese_lin_mu = numeric(0)
      empty_metrics$avg_mse_lin_mu = numeric(0)
      empty_metrics$avg_bias_lin_sigma = numeric(0)
      empty_metrics$avg_ese_lin_sigma = numeric(0)
      empty_metrics$avg_mse_lin_sigma = numeric(0)
    }
    
    if(study_poly2){
      empty_metrics$avg_bias_poly2_mu = numeric(0)
      empty_metrics$avg_ese_poly2_mu = numeric(0)
      empty_metrics$avg_mse_poly2_mu = numeric(0)
      empty_metrics$avg_bias_poly2_sigma = numeric(0)
      empty_metrics$avg_ese_poly2_sigma = numeric(0)
      empty_metrics$avg_mse_poly2_sigma = numeric(0)
    }
    
    if(study_poly4){
      empty_metrics$avg_bias_poly4_mu = numeric(0)
      empty_metrics$avg_ese_poly4_mu = numeric(0)
      empty_metrics$avg_mse_poly4_mu = numeric(0)
      empty_metrics$avg_bias_poly4_sigma = numeric(0)
      empty_metrics$avg_ese_poly4_sigma = numeric(0)
      empty_metrics$avg_mse_poly4_sigma = numeric(0)
    }
    
    if(study_poly6){
      empty_metrics$avg_bias_poly6_mu = numeric(0)
      empty_metrics$avg_ese_poly6_mu = numeric(0)
      empty_metrics$avg_mse_poly6_mu = numeric(0)
      empty_metrics$avg_bias_poly6_sigma = numeric(0)
      empty_metrics$avg_ese_poly6_sigma = numeric(0)
      empty_metrics$avg_mse_poly6_sigma = numeric(0)
    }
    
    if(study_poly12){
      empty_metrics$avg_bias_poly12_mu = numeric(0)
      empty_metrics$avg_ese_poly12_mu = numeric(0)
      empty_metrics$avg_mse_poly12_mu = numeric(0)
      empty_metrics$avg_bias_poly12_sigma = numeric(0)
      empty_metrics$avg_ese_poly12_sigma = numeric(0)
      empty_metrics$avg_mse_poly12_sigma = numeric(0)
    }

    
    metrics_names <- colnames(empty_metrics)
    
    
    # Setting up main simulation function
    run_sim <- function(x, params) {
      
      # Generate data
      data <- asp23pSpline::GenerateData(x = x, params = params, sorted = TRUE, randomness = TRUE)
      y <- data$y
      
      while(TRUE) {
        
        # Estimate Linear LS model ----
        model_lin <- 
          tryCatch({
          if (study_lin) {
            lmls::lmls(y ~ x, scale = y ~ x, data)
          }
        }, error = function(e) {})
        
        # Estimate LS Polynomial of Degree 2 ----
        model_poly2 <-
          tryCatch({
            if (study_poly2) {
              lmls::lmls(y ~ poly(x, 2), scale = y ~ poly(x, 2), data)
            }
          }, error = function(e) {})
        
        # Estimate LS Polynomial of Degree 4 ----
        model_poly4 <-
          tryCatch({
            if (study_poly4) {
              lmls::lmls(y ~ poly(x, 4), scale = y ~ poly(x, 4), data)
            }
          }, error = function(e) {})
          
        
        # Estimate LS Polynomial of Degree 6 ----
        model_poly6 <-
          tryCatch({
            if (study_poly6) {
              lmls::lmls(y ~ poly(x, 6), scale = y ~ poly(x, 6), data)
            }
          }, error = function(e) {})
        
        # Estimate LS Polynomial of Degree 12 ----
        model_poly12 <-
          tryCatch({
            if (study_poly12) {
              lmls::lmls(y ~ poly(x, 12), scale = y ~ poly(x, 12), data)
            }
          }, error = function(e) {})
        
        if (inherits(model_lin, "try-error") || 
            inherits(model_poly2, "try-error") || 
            inherits(model_poly4, "try-error") || 
            inherits(model_poly6, "try-error") || 
            inherits(model_poly12, "try-error")) {
          next
        }
        
        break
      }
      
      # Save estimates for mu and sigma and append them to matrices
      if(study_lin) {
        # Mu
        lin_mu_hat <- model_lin$fitted.values$location
        # Sigma
        lin_sigma_hat <- model_lin$fitted.values$scale
      }
      
      if(study_poly2) {
        # Mu
        poly2_mu_hat <- model_poly2$fitted.values$location
        # Sigma
        poly2_sigma_hat <- model_poly2$fitted.values$scale
      }
      
      if(study_poly4) {
        # Mu
        poly4_mu_hat <- model_poly4$fitted.values$location
        # Sigma
        poly4_sigma_hat <- model_poly4$fitted.values$scale
      }
      
      if(study_poly6) {
        # Mu
        poly6_mu_hat <- model_poly6$fitted.values$location
        # Sigma
        poly6_sigma_hat <- model_poly6$fitted.values$scale
      }
      
      if(study_poly12) {
        # Mu
        poly12_mu_hat <- model_poly12$fitted.values$location
        # Sigma
        poly12_sigma_hat <- model_poly12$fitted.values$scale
      }
      
      
      output <- cbind(
        lin_mu_hat, lin_sigma_hat,
        poly2_mu_hat, poly2_sigma_hat, 
        poly4_mu_hat, poly4_sigma_hat, 
        poly6_mu_hat, poly6_sigma_hat, 
        poly12_mu_hat, poly12_sigma_hat
        )
      return(output)
      }
    
    
    # Iterate through different randomly generated functions to evaluate
    for(func in functions) { 
      
      if(is.na(time_elapsed)) {message("Starting simulation study...\n\n")}
      
      message("########################################")
      message(paste("Function", func))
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
        message(paste(" = Function", func))
        message(paste0(" Setting number of observations to ", n, " (n-vector: ", paste(n_vec, collapse = ", "), ")."))
        message(paste0(" Starting ", n_sim, " parallelized simulation runs.")) 
        
        # Initialize vector x with equidistant data points to analyze estimated and real value at given datapoints for x
        x <- seq(0, 25, length.out = n) # we stay with the interval [0, 25] throughout the whole simulation study
        
        # Initialize metrics
        metrics_lin <- NULL
        metrics_poly2 <- NULL
        metrics_poly4 <- NULL
        metrics_poly6 <- NULL
        metrics_poly12 <- NULL
        
        if(study_lin) {
          lin_mu_hat <- matrix(NA, nrow = n, ncol = n_sim)
          lin_sigma_hat <- matrix(NA, nrow = n, ncol = n_sim)
        }
        
        if(study_poly2) {
          poly2_mu_hat <- matrix(NA, nrow = n, ncol = n_sim)
          poly2_sigma_hat <- matrix(NA, nrow = n, ncol = n_sim)
        }
        
        if(study_poly4) {
          poly4_mu_hat <- matrix(NA, nrow = n, ncol = n_sim)
          poly4_sigma_hat <- matrix(NA, nrow = n, ncol = n_sim)
        }
        
        if(study_poly6) {
          poly6_mu_hat <- matrix(NA, nrow = n, ncol = n_sim)
          poly6_sigma_hat <- matrix(NA, nrow = n, ncol = n_sim)
        }
        
        if(study_poly12) {
          poly12_mu_hat <- matrix(NA, nrow = n, ncol = n_sim)
          poly12_sigma_hat <- matrix(NA, nrow = n, ncol = n_sim)
        }
        
        
        # Get DGP function values vector for mu and sigma
        real_mu <- 
          RealMu(x, params)
        real_sigma <- 
          RealSigma(x, params)
        
        # Run predefined number of simulation runs per function and n value ----
        # Running parallelized runs independent. Seed does not depend on running device (workers) 
        registerDoRNG((func + n)*33)
        results <- foreach(run = 1:n_sim, .combine = "cbind") %dopar% run_sim(x, params)
        Sys.sleep(6)
        
        # Assign the extracted vector to the corresponding matrix column based on i
        # Extract and assign vectors to matrices
        # Extract and assign vectors to matrices
        matrix_lin_mu_hat <- results[, seq(1, dim(results)[2], by = 10)]
        matrix_lin_sigma_hat <- results[, seq(2, dim(results)[2], by = 10)]
        
        matrix_poly2_mu_hat <- results[, seq(3, dim(results)[2], by = 10)]
        matrix_poly2_sigma_hat <- results[, seq(4, dim(results)[2], by = 10)]
        
        matrix_poly4_mu_hat <- results[, seq(5, dim(results)[2], by = 10)]
        matrix_poly4_sigma_hat <- results[, seq(6, dim(results)[2], by = 10)]
        
        matrix_poly6_mu_hat <- results[, seq(7, dim(results)[2], by = 10)]
        matrix_poly6_sigma_hat <- results[, seq(8, dim(results)[2], by = 10)]
        
        matrix_poly12_mu_hat <- results[, seq(9, dim(results)[2], by = 10)]
        matrix_poly12_sigma_hat <- results[, seq(10, dim(results)[2], by = 10)]

        
        
        # Calculate metrics ----
        if(study_lin) {
          avg_lin_mu <- rowMeans(matrix_lin_mu_hat)
          avg_lin_sigma <- rowMeans(matrix_lin_sigma_hat)
          
          bias_lin_mu <- avg_lin_mu - real_mu
          bias_lin_sigma <- avg_lin_sigma - real_sigma
          
          avg_bias_lin_mu <- mean(bias_lin_mu)
          avg_bias_lin_sigma <- mean(bias_lin_sigma)
          
          ese_lin_mu <- sqrt(1/(n_sim - 1) * rowSums((matrix_lin_mu_hat - avg_lin_mu)^2))
          ese_lin_sigma <- sqrt(1/(n_sim - 1) * rowSums((matrix_lin_sigma_hat - avg_lin_sigma)^2))
          
          avg_ese_lin_mu <- mean(ese_lin_mu)
          avg_ese_lin_sigma <- mean(ese_lin_sigma)
          
          mse_lin_mu <- rowMeans((matrix_lin_mu_hat - real_mu)^2)
          mse_lin_sigma <- rowMeans((matrix_lin_sigma_hat - real_sigma)^2)
          
          avg_mse_lin_mu <- mean(mse_lin_mu)
          avg_mse_lin_sigma <- mean(mse_lin_sigma)
          
          metrics_lin <- c(avg_bias_lin_mu,
                           avg_ese_lin_mu,
                           avg_mse_lin_mu,
                           avg_bias_lin_sigma,
                           avg_ese_lin_sigma,
                           avg_mse_lin_sigma
          )
        }
        
        if(study_poly4) {
          avg_poly4_mu <- rowMeans(matrix_poly4_mu_hat)
          avg_poly4_sigma <- rowMeans(matrix_poly4_sigma_hat)
          
          bias_poly4_mu <- avg_poly4_mu - real_mu
          bias_poly4_sigma <- avg_poly4_sigma - real_sigma
          
          avg_bias_poly4_mu <- mean(bias_poly4_mu)
          avg_bias_poly4_sigma <- mean(bias_poly4_sigma)
          
          ese_poly4_mu <- sqrt(1/(n_sim - 1) * rowSums((matrix_poly4_mu_hat - avg_poly4_mu)^2))
          ese_poly4_sigma <- sqrt(1/(n_sim - 1) * rowSums((matrix_poly4_sigma_hat - avg_poly4_sigma)^2))
          
          avg_ese_poly4_mu <- mean(ese_poly4_mu)
          avg_ese_poly4_sigma <- mean(ese_poly4_sigma)
          
          mse_poly4_mu <- rowMeans((matrix_poly4_mu_hat - real_mu)^2)
          mse_poly4_sigma <- rowMeans((matrix_poly4_sigma_hat - real_sigma)^2)
          
          avg_mse_poly4_mu <- mean(mse_poly4_mu)
          avg_mse_poly4_sigma <- mean(mse_poly4_sigma)
          
          metrics_poly4 <- c(avg_bias_poly4_mu,
                             avg_ese_poly4_mu,
                             avg_mse_poly4_mu,
                             avg_bias_poly4_sigma,
                             avg_ese_poly4_sigma,
                             avg_mse_poly4_sigma
          )
        }
        
        # Metrics for poly2
        avg_poly2_mu <- rowMeans(matrix_poly2_mu_hat)
        avg_poly2_sigma <- rowMeans(matrix_poly2_sigma_hat)
        
        bias_poly2_mu <- avg_poly2_mu - real_mu
        bias_poly2_sigma <- avg_poly2_sigma - real_sigma
        
        avg_bias_poly2_mu <- mean(bias_poly2_mu)
        avg_bias_poly2_sigma <- mean(bias_poly2_sigma)
        
        ese_poly2_mu <- sqrt(1/(n_sim - 1) * rowSums((matrix_poly2_mu_hat - avg_poly2_mu)^2))
        ese_poly2_sigma <- sqrt(1/(n_sim - 1) * rowSums((matrix_poly2_sigma_hat - avg_poly2_sigma)^2))
        
        avg_ese_poly2_mu <- mean(ese_poly2_mu)
        avg_ese_poly2_sigma <- mean(ese_poly2_sigma)
        
        mse_poly2_mu <- rowMeans((matrix_poly2_mu_hat - real_mu)^2)
        mse_poly2_sigma <- rowMeans((matrix_poly2_sigma_hat - real_sigma)^2)
        
        avg_mse_poly2_mu <- mean(mse_poly2_mu)
        avg_mse_poly2_sigma <- mean(mse_poly2_sigma)
        
        metrics_poly2 <- c(avg_bias_poly2_mu,
                           avg_ese_poly2_mu,
                           avg_mse_poly2_mu,
                           avg_bias_poly2_sigma,
                           avg_ese_poly2_sigma,
                           avg_mse_poly2_sigma
        )
        
        
        if(study_poly6) {
          avg_poly6_mu <- rowMeans(matrix_poly6_mu_hat)
          avg_poly6_sigma <- rowMeans(matrix_poly6_sigma_hat)
          
          bias_poly6_mu <- avg_poly6_mu - real_mu
          bias_poly6_sigma <- avg_poly6_sigma - real_sigma
          
          avg_bias_poly6_mu <- mean(bias_poly6_mu)
          avg_bias_poly6_sigma <- mean(bias_poly6_sigma)
          
          ese_poly6_mu <- sqrt(1/(n_sim - 1) * rowSums((matrix_poly6_mu_hat - avg_poly6_mu)^2))
          ese_poly6_sigma <- sqrt(1/(n_sim - 1) * rowSums((matrix_poly6_sigma_hat - avg_poly6_sigma)^2))
          
          avg_ese_poly6_mu <- mean(ese_poly6_mu)
          avg_ese_poly6_sigma <- mean(ese_poly6_sigma)
          
          mse_poly6_mu <- rowMeans((matrix_poly6_mu_hat - real_mu)^2)
          mse_poly6_sigma <- rowMeans((matrix_poly6_sigma_hat - real_sigma)^2)
          
          avg_mse_poly6_mu <- mean(mse_poly6_mu)
          avg_mse_poly6_sigma <- mean(mse_poly6_sigma)
          
          metrics_poly6 <- c(avg_bias_poly6_mu,
                             avg_ese_poly6_mu,
                             avg_mse_poly6_mu,
                             avg_bias_poly6_sigma,
                             avg_ese_poly6_sigma,
                             avg_mse_poly6_sigma
          )
        }
        
        if(study_poly12) {
          avg_poly12_mu <- rowMeans(matrix_poly12_mu_hat)
          avg_poly12_sigma <- rowMeans(matrix_poly12_sigma_hat)
          
          bias_poly12_mu <- avg_poly12_mu - real_mu
          bias_poly12_sigma <- avg_poly12_sigma - real_sigma
          
          avg_bias_poly12_mu <- mean(bias_poly12_mu)
          avg_bias_poly12_sigma <- mean(bias_poly12_sigma)
          
          ese_poly12_mu <- sqrt(1/(n_sim - 1) * rowSums((matrix_poly12_mu_hat - avg_poly12_mu)^2))
          ese_poly12_sigma <- sqrt(1/(n_sim - 1) * rowSums((matrix_poly12_sigma_hat - avg_poly12_sigma)^2))
          
          avg_ese_poly12_mu <- mean(ese_poly12_mu)
          avg_ese_poly12_sigma <- mean(ese_poly12_sigma)
          
          mse_poly12_mu <- rowMeans((matrix_poly12_mu_hat - real_mu)^2)
          mse_poly12_sigma <- rowMeans((matrix_poly12_sigma_hat - real_sigma)^2)
          
          avg_mse_poly12_mu <- mean(mse_poly12_mu)
          avg_mse_poly12_sigma <- mean(mse_poly12_sigma)
          
          metrics_poly12 <- c(avg_bias_poly12_mu,
                              avg_ese_poly12_mu,
                              avg_mse_poly12_mu,
                              avg_bias_poly12_sigma,
                              avg_ese_poly12_sigma,
                              avg_mse_poly12_sigma
          )
        }
        


        
        # Append mean metrics to metrics data frame per function
        newrow <- c(n, metrics_lin, metrics_poly2, metrics_poly4, metrics_poly6, metrics_poly12)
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
      Sys.sleep(6)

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
      "functions: ", deparse(functions), "\n",
      "Study lin: ", ifelse(study_lin, "yes", "no"), "\n",
      "Study poly2: ", ifelse(study_poly2, "yes", "no"), "\n",
      "Study poly4: ", ifelse(study_poly4, "yes", "no"), "\n",
      "Study poly6: ", ifelse(study_poly6, "yes", "no"), "\n",
      "Study poly12: ", ifelse(study_poly12, "yes", "no"), "\n",
      sep = ""
    )
    file_path <- file.path(dirname, file_name)
    cat(content, file = file_path)
    message("Saved info file to:", file_path, "\n")
    
  }
