RunSimulationStudy_Compare_Approaches <- 
  function(n,
           n_sim,
           functions) {
    # Record start time for the simulation study
    start_time <- Sys.time()
    time_elapsed <- NA
    
    
    # Create export folder:
    output_time <- format(start_time, "%F_%H%M")
    dirname <- paste0("./Paper/SimulationStudy/FitsData_CompareApproach/result_", output_time, "/")
    dir.create(dirname)
    
    # Initialize a empty data frame to store fits
    empty_fits <- 
      data.frame(
        n = numeric(0)
      )
    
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

    # Setting up main simulation function
    run_sim <- function(x, params) {
      while (TRUE) {
        # Generate data
        data <-
          asp23pSpline::GenerateData(
            x = x,
            params = params,
            sorted = TRUE,
            randomness = TRUE
          )
        y <- data$y
        
        # Estimate P-Spline ----
        modelP <-
          try({
            asp23pSpline::EstimateSplines(
              x,
              y,
              knots = 30,
              degree = 3,
              penalized = TRUE,
              quantile_based = FALSE,
              init_method = "WLS",
              lambda_criterion = "GAIC",
              trace = FALSE
            )
          }, silent = TRUE)
        
        if (inherits(modelP, "try-error")) {
          next
        }
        
        # Estimate B-Spline ----
        modelB <- NA
        modelB <-
          try({
            asp23pSpline::EstimateSplines(
              x = x,
              y = y,
              penalized = FALSE,
              init_method = "WLS",
              knots = 30,
              degree = 3,
              trace = FALSE
            )
          },
          silent = TRUE)
        
        if (inherits(modelB, "try-error")) {
          next
        }
        
        
        # Estimate Linear LS model ----
        model_lin <- lmls::lmls(y ~ x, scale = y ~ x, data)
        
        # Estimate LS Polynomial of Degree 2 ----
        model_poly2 <-
          lmls::lmls(y ~ poly(x, 2), scale = y ~ poly(x, 2), data)
        
        # Estimate LS Polynomial of Degree 4 ----
        model_poly4 <-
          lmls::lmls(y ~ poly(x, 4), scale = y ~ poly(x, 4), data)
        
        # Estimate LS Polynomial of Degree 6 ----
        model_poly6 <-
          lmls::lmls(y ~ poly(x, 6), scale = y ~ poly(x, 6), data)
        
        ## Estimate LS Polynomial of Degree 8 ----
        #model_poly8 <- lmls::lmls(y ~ poly(x, 8), scale = y ~ poly(x, 8), data)
        #
        ## Estimate LS Polynomial of Degree 10 ----
        #model_poly10 <- lmls::lmls(y ~ poly(x, 10), scale = y ~ poly(x, 10), data)
        
        # Estimate LS Polynomial of Degree 12 ----
        model_poly12 <- NA
        model_poly12 <-
          try({
            lmls::lmls(y ~ poly(x, 12), scale = y ~ poly(x, 12), data)
          },
          silent = TRUE)
        
        if (inherits(model_poly12, "try-error")) {
          next
        }
        
        
        break
      }
      
      # Save estimates for mu and sigma and append them to matrices
      
      # B-Spline
      B_mu_hat <- modelB$fitted$location
      B_sigma_hat <- modelB$fitted$scale
      
      # P-Spline
      P_mu_hat <- modelP$fitted$location
      P_sigma_hat <- modelP$fitted$scale

      # Linear Model
      lin_mu_hat <- model_lin$fitted.values$location
      lin_sigma_hat <- model_lin$fitted.values$scale
      
      # Polynomial Degree 2
      poly2_mu_hat <- model_poly2$fitted.values$location
      poly2_sigma_hat <- model_poly2$fitted.values$scale
      
      # Polynomial Degree 4
      poly4_mu_hat <- model_poly4$fitted.values$location
      poly4_sigma_hat <- model_poly4$fitted.values$scale
      
      # Polynomial Degree 6
      poly6_mu_hat <- model_poly6$fitted.values$location
      poly6_sigma_hat <- model_poly6$fitted.values$scale
      
     ## Polynomial Degree 8
     #poly8_mu_hat <- model_poly8$fitted.values$location
     #poly8_sigma_hat <- model_poly8$fitted.values$scale
     #
     ## Polynomial Degree 10
     #poly10_mu_hat <- model_poly10$fitted.values$location
     #poly10_sigma_hat <- model_poly10$fitted.values$scale
      
      # Polynomial Degree 12
      poly12_mu_hat <- model_poly12$fitted.values$location
      poly12_sigma_hat <- model_poly12$fitted.values$scale
      

      output <- cbind(
        B_mu_hat, B_sigma_hat,
        P_mu_hat, P_sigma_hat,
        lin_mu_hat, lin_sigma_hat,
        poly2_mu_hat, poly2_sigma_hat,
        poly4_mu_hat, poly4_sigma_hat,
        poly6_mu_hat, poly6_sigma_hat,
        #poly8_mu_hat, poly8_sigma_hat,
        #poly10_mu_hat, poly10_sigma_hat,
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
      
      # Initialize new empty fits
      fits <- empty_fits
      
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
      
        
        # Calculate time elapsed
        message(paste(" = Function", func))
        message(paste0(" Setting number of observations to ", n))
        message(paste0(" Starting ", n_sim, " parallelized simulation runs.")) 
        
        # Initialize vector x with equidistant data points to analyze estimated and real value at given datapoints for x
        x <- seq(0, 25, length.out = n) # we stay with the interval [0, 25] throughout the whole simulation study
        
        # Create matrices for mu and sigma
        
        # B-Spline Model
        B_mu_hat <- matrix(NA, nrow = n, ncol = n_sim)
        B_sigma_hat <- matrix(NA, nrow = n, ncol = n_sim)
        
        # P-Spline Model
        P_mu_hat <- matrix(NA, nrow = n, ncol = n_sim)
        P_sigma_hat <- matrix(NA, nrow = n, ncol = n_sim)
        
        # Linear Model
        lin_mu_hat <- matrix(NA, nrow = n, ncol = n_sim)
        lin_sigma_hat <- matrix(NA, nrow = n, ncol = n_sim)
        
        # Polynomial Degree 2
        poly2_mu_hat <- matrix(NA, nrow = n, ncol = n_sim)
        poly2_sigma_hat <- matrix(NA, nrow = n, ncol = n_sim)
        
        # Polynomial Degree 4
        poly4_mu_hat <- matrix(NA, nrow = n, ncol = n_sim)
        poly4_sigma_hat <- matrix(NA, nrow = n, ncol = n_sim)
        
        # Polynomial Degree 6
        poly6_mu_hat <- matrix(NA, nrow = n, ncol = n_sim)
        poly6_sigma_hat <- matrix(NA, nrow = n, ncol = n_sim)
        
        ## Polynomial Degree 8
        #poly8_mu_hat <- matrix(NA, nrow = n, ncol = n_sim)
        #poly8_sigma_hat <- matrix(NA, nrow = n, ncol = n_sim)
        #
        ## Polynomial Degree 10
        #poly10_mu_hat <- matrix(NA, nrow = n, ncol = n_sim)
        #poly10_sigma_hat <- matrix(NA, nrow = n, ncol = n_sim)
        
        # Polynomial Degree 12
        poly12_mu_hat <- matrix(NA, nrow = n, ncol = n_sim)
        poly12_sigma_hat <- matrix(NA, nrow = n, ncol = n_sim)
        
        
        # Get DGP function values vector for mu and sigma
        real_mu <- 
          RealMu(x, params)
        real_sigma <- 
          RealSigma(x, params)
        
        # Run predefined number of simulation runs per function and n value ----
        # Running parallelized runs independent. Seed does not depend on running device (workers) 
        registerDoRNG((func + n)*33)
        results <- foreach(run = 1:n_sim, .combine = "cbind") %dopar% run_sim(x, params)
        #Sys.sleep(5)
        
        # Assign the extracted vector to the corresponding matrix column based on i
          # Bei Änderungen immer das "by" und die seq anpassen!!!!
        matrix_B_mu_hat <- results[, seq(1, dim(results)[2], by = 14)]
        matrix_B_sigma_hat <- results[, seq(2, dim(results)[2], by = 14)]
        
        matrix_P_mu_hat <- results[, seq(3, dim(results)[2], by = 14)]
        matrix_P_sigma_hat <- results[, seq(4, dim(results)[2], by = 14)]
        
        matrix_lin_mu_hat <- results[, seq(5, dim(results)[2], by = 14)]  # jede 14. Spalte ab Spalte 1
        matrix_lin_sigma_hat <- results[, seq(6, dim(results)[2], by = 14)] # jede 14. Spalte ab Spalte 2 etc..
        
        matrix_poly2_mu_hat <- results[, seq(7, dim(results)[2], by = 14)]
        matrix_poly2_sigma_hat <- results[, seq(8, dim(results)[2], by = 14)]
        
        matrix_poly4_mu_hat <- results[, seq(9, dim(results)[2], by = 14)]
        matrix_poly4_sigma_hat <- results[, seq(10, dim(results)[2], by = 14)]
        
        matrix_poly6_mu_hat <- results[, seq(11, dim(results)[2], by = 14)]
        matrix_poly6_sigma_hat <- results[, seq(14, dim(results)[2], by = 14)]
        
        #matrix_poly8_mu_hat <- results[, seq(13, dim(results)[2], by = 18)]
        #matrix_poly8_sigma_hat <- results[, seq(14, dim(results)[2], by = 18)]
        
        #matrix_poly10_mu_hat <- results[, seq(15, dim(results)[2], by = 18)]
        #matrix_poly10_sigma_hat <- results[, seq(16, dim(results)[2], by = 18)]
        
        matrix_poly12_mu_hat <- results[, seq(13, dim(results)[2], by = 14)]
        matrix_poly12_sigma_hat <- results[, seq(14, dim(results)[2], by = 14)]

        
        # Calculate fits for models
        avg_B_mu <- rowMeans(matrix_B_mu_hat)
        avg_B_sigma <- rowMeans(matrix_B_sigma_hat)
        
        avg_P_mu <- rowMeans(matrix_P_mu_hat)
        avg_P_sigma <- rowMeans(matrix_P_sigma_hat)
        
        avg_lin_mu <- rowMeans(matrix_lin_mu_hat)
        avg_lin_sigma <- rowMeans(matrix_lin_sigma_hat)
        
        avg_poly2_mu <- rowMeans(matrix_poly2_mu_hat)
        avg_poly2_sigma <- rowMeans(matrix_poly2_sigma_hat)
        
        avg_poly4_mu <- rowMeans(matrix_poly4_mu_hat)
        avg_poly4_sigma <- rowMeans(matrix_poly4_sigma_hat)
        
        avg_poly6_mu <- rowMeans(matrix_poly6_mu_hat)
        avg_poly6_sigma <- rowMeans(matrix_poly6_sigma_hat)
        
        #avg_poly8_mu <- rowMeans(matrix_poly8_mu_hat)
        #avg_poly8_sigma <- rowMeans(matrix_poly8_sigma_hat)
        #
        #avg_poly10_mu <- rowMeans(matrix_poly10_mu_hat)
        #avg_poly10_sigma <- rowMeans(matrix_poly10_sigma_hat)
        
        avg_poly12_mu <- rowMeans(matrix_poly12_mu_hat)
        avg_poly12_sigma <- rowMeans(matrix_poly12_sigma_hat)

        
        # Define the fits data frame
        fits <- data.frame(
          avg_fit_mu_B = avg_B_mu,
          avg_fit_sigma_B = avg_B_sigma,
          avg_fit_mu_P = avg_P_mu,
          avg_fit_sigma_P = avg_P_sigma,
          avg_fit_mu_lin = avg_lin_mu,
          avg_fit_sigma_lin = avg_lin_sigma,
          avg_fit_mu_poly2 = avg_poly2_mu,
          avg_fit_sigma_poly2 = avg_poly2_sigma,
          avg_fit_mu_poly4 = avg_poly4_mu,
          avg_fit_sigma_poly4 = avg_poly4_sigma,
          avg_fit_mu_poly6 = avg_poly6_mu,
          avg_fit_sigma_poly6 = avg_poly6_sigma,
          #avg_fit_mu_poly8 = avg_poly8_mu,
          #avg_fit_sigma_poly8 = avg_poly8_sigma,
          #avg_fit_mu_poly10 = avg_poly10_mu,
          #avg_fit_sigma_poly10 = avg_poly10_sigma,
          avg_fit_mu_poly12 = avg_poly12_mu,
          avg_fit_sigma_poly12 = avg_poly12_sigma
        )
        
        # Rename the columns
        colnames(fits) <- c(
          "avg_fit_mu_B", "avg_fit_sigma_B",
          "avg_fit_mu_P", "avg_fit_sigma_P",
          "avg_fit_mu_lin", "avg_fit_sigma_lin",
          "avg_fit_mu_poly2", "avg_fit_sigma_poly2",
          "avg_fit_mu_poly4", "avg_fit_sigma_poly4",
          "avg_fit_mu_poly6", "avg_fit_sigma_poly6",
          #"avg_fit_mu_poly8", "avg_fit_sigma_poly8",
          #"avg_fit_mu_poly10", "avg_fit_sigma_poly10",
          "avg_fit_mu_poly12", "avg_fit_sigma_poly12"
        )
        
        message(" Done.")
        time_elapsed <- Sys.time() - start_time
        time_elapsed_seconds <- round(as.numeric(time_elapsed, unit = "secs") %% 60)
        time_elapsed_minutes <- floor(as.numeric(time_elapsed, unit = "mins"))
        
        message(paste0(" Time elapsed: [", time_elapsed_minutes, "m ", time_elapsed_seconds, "s]\n"))
        beep(10)

      # Save fits file in output directory
      output_file <- paste0("fits_func", func)
      rds_filename <- paste0(dirname, output_file, ".rds")
      saveRDS(fits, file = rds_filename)
      message("Saved ", output_file, " to ", rds_filename, "\n")
      
      # Remove file to clean RAM
      rm(fits)
      gc()
      #Sys.sleep(5)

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
      "n: ", n, "\n",
      "simulation runs: ", simulation_runs, "\n",
      "functions: ", deparse(functions), "\n",
      sep = ""
    )
    file_path <- file.path(dirname, file_name)
    cat(content, file = file_path)
    message("Saved info file to:", file_path, "\n")
    
  }
