####################
# Simulation Study
####################

source("./R/Helper/Helper_Functions.R")
source("./R/Data/Generate_Data.R")
source("./R/BasisFunctions/Create_Basis_Functions.R")
source("./R/Splines/EstimateSplines_Final_Function.R")

# Simulation study code ----

#' RunSimulationStudy
#'
#' The function \eqn{y = a*x* \sin{b*x}+c*x + d + + rand(n, \sd = (e * \sin{f * x})^2 + g + (h)*(x-i)^2)}
#' simulates different scenarios. RunSimulationStudy function performs a simulation study to evaluate our spline estimation algorithm.
#' It iterates through various combinations of parameters and data sizes to assess the performance
#' of our B-Spline and P-Spline estimation method.
#' By looking at estimated outcomes in comparison to the expected it can be ensured
#' the package functions as intended. Furthermore, unexpected behaviour can be discovered
#' and handled.
#'
#' @param m Number of knots
#' @param l Degree of the basis functions
#' @param d Number of basis functions
#' @param n_vec Vector of sample sizes for the simulation study.
#' @param simulation_runs The number of simulation runs per scenario
#' @param n_functions The total number of simulated functions to evaluate
#' @param study_B Boolean if the B-Spline should be looked at with the simulation run
#' @param study_P Boolean if the P-Spline should be looked at with the simulation run
#' 
#' @examples
#' RunSimulationStudy(m = 40,l = 3, d = m + l - 1, n_vec = c(50,200,500,800),
#'                    simulation_runs = 30, n_functions = 10, study_B = T, study_P = T)
RunSimulationStudy <- 
  function(m, l, d, n_vec, simulation_runs, n_functions, study_B = TRUE, study_P = TRUE) {
    
    # Record start time for the simulation study
    start_time <- Sys.time()
    time_elapsed <- NA
    
    # Iterate through different randomly generated functions to evaluate
    for(func in 1:n_functions) { 

      if(is.na(time_elapsed)) {message("Starting simulation study...\n\n")}
      
      message("######################")
      message(paste("Function", func, "of", n_functions))
      message("----------------------")
      
      # Initialize a data frame to store metrics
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
      
      # Generate a set of random function parameters
      param_list <- GenerateParameter()
      message(paste("Generated Parameters:"))
      message(paste(  "a: ", round(param_list$a, 2) ,
                    ", b: ", round(param_list$b, 2),
                    ", c: ", round(param_list$c, 2),
                    ", d: ", round(param_list$d, 2),
                    ", e: ", round(param_list$e, 2),
                    ", f: ", round(param_list$f, 2),
                    ", g: ", round(param_list$g, 2),
                    ", h: ", round(param_list$h, 2),
                    ", i: ", round(param_list$i, 2)))
      message("######################")
      
      m_init <- m
      
      # Iterate through different sample sizes per function
      for(n in n_vec) {
        
        # Calculate time elapsed
        time_elapsed <- Sys.time() - start_time
        time_elapsed_seconds <- round(as.numeric(time_elapsed, unit = "secs") %% 60)
        time_elapsed_minutes <- floor(as.numeric(time_elapsed, unit = "mins"))
        
        message(paste0("\n Time elapsed: [", time_elapsed_minutes, "m ", time_elapsed_seconds, "s]"))
        message(paste(" Function", func, "of", n_functions))
        message(paste(" Now running with", n, "obervations of n-vector", paste(n_vec, collapse = ", ")))
        
        # Initialize metrics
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
        
        # Run predefined number of simulation runs per function and n value
        sim_run <- 1
        while(sim_run <= simulation_runs) {
          message(paste("  Simulation run", sim_run, "of", simulation_runs))
          
          # Generate data
          data <- GenerateData(n = n, param_list = param_list)
          z <- data$x 
          y <- data$y
          
          m <- m_init
          
          # Estimate B-Spline ----
          if(study_B) {
            B_estimation <- 
              try({EstimateSplines(x = z, y = y, 
                                   knots = m, degree = l,
                                   quantile_based = FALSE,
                                   spline_type = "B", simstudy = TRUE)},
                  silent = TRUE)
            
            # Rerun current simulation run on numerical computation error 
            if(class(B_estimation) == "try-error"){ 
              message("     Computational error in simulation run ", sim_run, ".", " Probably too few obervations or inconvenient settings for controls. Trying again with new data.")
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
                  trace = FALSE,
                  simstudy = TRUE
                )
              }, silent = TRUE)
            
            # Rerun current simulation run on numerical computation error 
            if(class(P_estimation) == "try-error"){ 
              message("     Computational error in simulation run ", sim_run, ".", " Probably too few obervations or inconvenient settings for controls. Trying again with new data.")
              next
            }
          }
                
        # Calculate metrics for B-Spline ----
        if(study_B) {
          # Mu
          B_mu_hat <- B_estimation$fitted$location
          # Bias
          bias_B <- bias_B + mean(B_mu_hat - y)
          # Empirical Standard Deviation
          esd_B <- esd_B + sqrt(1/(n-1)*sum((B_mu_hat - y))^2)
          # MSE
          mse_B <- mse_B + 1/n * sum(B_mu_hat - y)^2
        }
        
        # Calculate metrics for P-Spline ----
        if(study_P) {
          # Mu
          P_mu_hat <- P_estimation$fitted$location
          # Bias
          bias_P <- bias_P + mean(P_mu_hat - y)
          # Empirical Standard Deviation
          esd_P <- esd_P + sqrt(1/(n-1)*sum((P_mu_hat - y))^2)
          # MSE
          mse_P <- mse_P + 1/n * sum(P_mu_hat - y)^2 
        }
          
        sim_run <- sim_run + 1
        }
    
        # Calculate mean metrics over all simulation runs per function and n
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
        
        # Append mean metrics to metrics data frame per function
        newrow <- c(n, metrics_B, metrics_P)
        metrics <- rbind(metrics, newrow)
        
      }
      
      # Store simulation parameters and results in attributes of metrics data frame
      attr(metrics, "DGP_parameters") <- param_list
      attr(metrics, "sim_runs") <- simulation_runs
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


# Initialize simulation study ----

# Study parameters 
n_vec <- c(50, 200, 500, 800, 1000) # Proposal: c(50, 200, 500, 800, 1000)
simulation_runs <- 30 # Proposal: 30
n_functions <- 10  # Proposal: 10
study_B <- TRUE
study_P <- TRUE

# Spline parameters 
m <- 40
l <- 3 
d <- m + l - 1


# Run simulation study ----
RunSimulationStudy(m, l, d, n_vec, simulation_runs, n_functions, study_B, study_P)



#############################
# Visualize the performance measurements:
# Plotting metrics value (y-axis) over different n (x- axis) (One plot per metric)----

#metrics_func1 <- readRDS("./SimulationStudy/metrics_func1.rds")
#metrics_func2 <- readRDS("./SimulationStudy/metrics_func2.rds")
#metrics_func3 <- readRDS("./SimulationStudy/metrics_func3.rds")
#metrics_func4 <- readRDS("./SimulationStudy/metrics_func4.rds")
#metrics_func5 <- readRDS("./SimulationStudy/metrics_func5.rds")
#
#
#----------------------
## Bias for mu
#
#plot(metrics_func1$n, metrics_func1$bias_P, type = "line", col = "red")
#lines(metrics_func3$n, metrics_func3$bias_P, type = "line", col = "blue")
#lines(metrics_func4$n, metrics_func4$bias_P, type = "line", col = "orange")
#lines(metrics_func5$n, metrics_func5$bias_P, type = "line", col = "purple")
#lines(metrics_func1$n, metrics_func1$bias_P, type = "line", col = "green")
#abline(h=0)
#
#ggplot() +
#  geom_line(aes(x = n, y = bias_P), metrics_func1) +
#  geom_line(aes(x = n, y = bias_P), metrics_func2) +
#  geom_line(aes(x = n, y = bias_P), metrics_func3) +
#  geom_line(aes(x = n, y = bias_P), metrics_func4) +
#  geom_line(aes(x = n, y = bias_P), metrics_func5) 
#
#
#ggplot() +
#  geom_line(aes(x = n, y = bias_B, color = "1"), metrics_func1) +
#  geom_line(aes(x = n, y = bias_B, color = "2"), metrics_func2) +
#  geom_line(aes(x = n, y = bias_B, color = "3"), metrics_func3) #+
#  #geom_line(aes(x = n, y = bias_B, color = "4"), metrics_func4) +
#  #geom_line(aes(x = n, y = bias_B, color = "5"), metrics_func5) 
#
#
#----------------------
#
## Empirical standard deviation for mu
#
#plot(metrics_func3$n, metrics_func3$esd_P, type = "line", col = "blue")
#plot(metrics_func2$n, metrics_func2$esd_P, type = "line", col = "red")
#plot(metrics_func4$n, metrics_func4$esd_P, type = "line", col = "yellow")
#lines(metrics_func5$n, metrics_func5$esd_P, type = "line", col = "purple")
#lines(metrics_func1$n, metrics_func1$esd_P, type = "line", col = "green")
#
#
#----------------------
#
## Mean squared error for mu
#
#plot(metrics_func2$n, metrics_func2$mse_P, type = "line", col = "red")
#plot(metrics_func3$n, metrics_func3$mse_P, type = "line", col = "blue")
#plot(metrics_func4$n, metrics_func4$mse_P, type = "line", col = "yellow")
#plot(metrics_func5$n, metrics_func5$mse_P, type = "line", col = "purple")
#plot(metrics_func1$n, metrics_func1$mse_P, type = "line", col = "green")
#abline(h=0)
#
#plot(metrics_func2$n, metrics_func2$mse_B, type = "line", col = "red")
#plot(metrics_func3$n, metrics_func3$mse_B, type = "line", col = "blue")
#plot(metrics_func4$n, metrics_func4$mse_B, type = "line", col = "yellow")
#plot(metrics_func5$n, metrics_func5$mse_B, type = "line", col = "purple")
#plot(metrics_func1$n, metrics_func1$mse_B, type = "line", col = "green")
#abline(h=0)
#
#ggplot() +
#  #geom_line(aes(x = n, y = mse_P), metrics_func1) +
#  geom_line(aes(x = n, y = mse_P), metrics_func2) +
#  geom_line(aes(x = n, y = mse_P), metrics_func3) +
#  geom_line(aes(x = n, y = mse_P), metrics_func4) +
#  geom_line(aes(x = n, y = mse_P), metrics_func5) 
#  
#

#----------------------
#----------------------
# Compare P-Spline with B-Spline 
#
#MSE
#
#plot(metrics_func1$n, metrics_func1$mse_B, type = "line", col = "blue")
#lines(metrics_func1$n, metrics_func1$mse_P, col = "red")
#
#
#Bias
#
#plot(metrics_func1$n, abs(metrics_func1$bias_B), type = "line", col = "blue")
#lines(metrics_func1$n, abs(metrics_func1$bias_P), col = "red")
#
#ESD
#
#plot(metrics_func1$n, metrics_func1$esd_B, type = "line", col = "blue")
#lines(metrics_func1$n, metrics_func1$esd_P, col = "red")
#
#

