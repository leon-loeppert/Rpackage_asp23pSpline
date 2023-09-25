############################################
# Visualize the performance measures:
# Plotting metrics value (y-axis) over different n (x- axis) (One plot per metric)----
############################################

library(dplyr)
library(ggplot2)
library(ggpubr)
library(cowplot)
library(foreach)

## Load metrics
metrics_data <- list.files("./Paper/SimulationStudy/MetricsData/result_2023-09-25_0815", 
                           pattern = "^metrics_func", full.names = TRUE)[c(1,2,6,9,10)]
for (i in 1:length(metrics_data)) {
  assign(
    tools::file_path_sans_ext(basename(metrics_data))[i],
    readRDS(metrics_data[i])
  )
}


# Combine data for plotting
metrics_names <- ls(pattern = "^metrics_f")[c(1,2,6,9,10)]
combined_data <- do.call(rbind, lapply(metrics_names, get))
source_names <- rep(paste0("Func", 1:length(metrics_names)), each = nrow(get(metrics_names[1])))
combined_data$Source <- factor(source_names)

############################# analyse the metrices and latex output------
metarray <- list(metrics_func1,metrics_func10,metrics_func5,metrics_func8,
                 metrics_func9)

#generate the Output for the latex file
# 100,800,1500
#bias, ese,mse
# mu or sigma

#metrics_func1
#metrics_func5
#metrics_func8
#metrics_func9
#metrics_func10

#round(attributes(metrics_func1)$DGP_parameters,2)
#round(attributes(metrics_func5)$DGP_parameters,2)
#round(attributes(metrics_func8)$DGP_parameters,2)
#round(attributes(metrics_func9)$DGP_parameters,2)
#round(attributes(metrics_func10)$DGP_parameters,2)

latex_output_performance_measurement <- function(interest) {
  
  met_t <- list()
  
  for(i in 1:length(metarray)) {
    if(i == 1) {
      latex_text = ""
    }
    
    if(interest == "P_mu") {
      met_data <- as.data.frame(metarray[[i]])%>% filter(n == 150 | n == 1000 | n == 2000) %>%
        select(n, avg_bias_P_mu, avg_ese_P_mu,avg_mse_P_mu)
    } 
    else if( interest == "B_mu"){
      met_data <- as.data.frame(metarray[[i]])%>% filter(n == 150 | n == 1000 | n == 2000) %>%
        select(n, avg_bias_B_mu, avg_ese_B_mu,avg_mse_B_mu)
    }
    else if (interest == "P_sigma") {
      met_data <- as.data.frame(metarray[[i]])%>% filter(n == 150 | n == 1000 | n == 2000) %>%
        select(n, avg_bias_P_sigma, avg_ese_P_sigma,avg_mse_P_sigma)
    }
    else if (interest == "B_sigma") {
      met_data <- as.data.frame(metarray[[i]])%>% filter(n == 150 | n == 1000 | n == 2000) %>%
        select(n, avg_bias_B_sigma, avg_ese_B_sigma,avg_mse_B_sigma)
    }
    
    met_t[[i]] <- t(met_data)
    latex_text <-
      paste0(latex_text,
             i," & ", round(met_t[[i]][2,1],2)," & ", round(met_t[[i]][2,2],2)," & ", round(met_t[[i]][2,3],2)," & ",
             round(met_t[[i]][3,1],2)," & ", round(met_t[[i]][3,2],2)," & ", round(met_t[[i]][3,3],2)," & ",
             round(met_t[[i]][4,1],2)," & ", round(met_t[[i]][4,2],2)," & ", round(met_t[[i]][4,3],2), " \\\\ ")
    
  }
  return(latex_text)
  
}

interest_vec <- c("P_mu","B_mu","P_sigma","B_sigma")
for(i in 1:length(interest_vec)) {
  interest = interest_vec[i]
  cat(latex_output_performance_measurement(interest), 
      file = paste(sep="","./Paper/Tables/PerformanceMeasurement/performance_measurement_",interest,".txt"))
}

#############################

plot_EstimationApproaches <- function(col1,col2,poly_degree,title,data) {
  
  model <- lmls(y ~ poly(x, poly_degree), ~ x, data)
  
  mu <- predict(model, type = "response", predictor = "location")
  sigma <- predict(model, type = "response", predictor = "scale")
  upper <- mu + 1.96 * sigma
  lower <- mu - 1.96 * sigma
  
  plot <- PlotSplines(data) +
    geom_line(aes(y = mu), linewidth = 1.2,  col = col1) +
    geom_line(aes(y = upper), linetype = "dashed", col = col2) +
    geom_line(aes(y = lower), linetype = "dashed", col = col2) + 
    labs(x = "z",
         y = "" ~ hat(mu)~ "") +
    geom_ribbon(
      aes(
        y = mu,
        ymin = lower,
        ymax = upper,
        linetype = "dashed"
      ),
      fill = col2,
      color = col2,
      alpha = 0.1,
      outline.type = "both",
      data = data.frame(x = data$x, y = mu)
    ) +
    labs(title = title)
  
 return(plot) 
}

#############################
############################# Compare different estimation approaches------

set.seed(4)
data <- GenerateData(params = attributes(metrics_func8)$DGP_parameters, n = 500,
                     randomness = TRUE,
                     min = 0, max = 25)
PlotSplines(data)
#----------------------lm----

plotLM <- plot_EstimationApproaches("darkgreen","lightgreen",
                                    poly_degree = 1,"Linear Model", data)

ggsave("./Paper/Graphics/6_SimStudy/Comparison_Estimation/Estimation_LM_plot.png", 
       plot = plotLM,bg = "white",unit = "px", width = 3900, height = 2800)

#----------------------polynomial estimation (2)-----

plotPM2 <- plot_EstimationApproaches("darkorchid4","darkorchid",#"darkgreen","lightgreen",
                                     poly_degree = 2, "Polynomial Model (Degree 2)", data)

ggsave("./Paper/Graphics/6_SimStudy/Comparison_Estimation/Estimation_PM2_plot.png", 
       plot = plotPM2, bg = "white",unit = "px", width = 3900, height = 2800)
#----------------------polynomial estimation (3)----

plotPM3 <- plot_EstimationApproaches("darkorchid4","darkorchid",#"darkgreen","lightgreen",
                                     poly_degree = 3, "Polynomial Model (Degree 3)", data)

ggsave("./Paper/Graphics/6_SimStudy/Comparison_Estimation/Estimation_PM3_plot.png", 
       plot = plotPM3, bg = "white",unit = "px", width = 3900, height = 2800)
#----------------------polynomial estimation (4)-----

plotPM4 <- plot_EstimationApproaches("darkorchid4","darkorchid",#"darkgreen","lightgreen",
                                     poly_degree = 4, "Polynomial Model (Degree 4)", data)

ggsave("./Paper/Graphics/6_SimStudy/Comparison_Estimation/Estimation_PM4_plot.png", 
       plot = plotPM4, bg = "white",unit = "px", width = 3900, height = 2800)
#----------------------polynomial estimation (6)----

plotPM6 <- plot_EstimationApproaches("darkorchid4","darkorchid",#
                                     poly_degree = 6, "Polynomial Model (Degree 6)", data)
plotPM6
ggsave("./Paper/Graphics/6_SimStudy/Comparison_Estimation/Estimation_PM6_plot.png", 
       plot = plotPM6, bg = "white",unit = "px", width = 3900, height = 2800)
#----------------------polynomial estimation (8)----

plotPM8 <- plot_EstimationApproaches("darkorchid4","darkorchid",#
                                     poly_degree = 8, "Polynomial Model (Degree 8)", data)

ggsave("./Paper/Graphics/6_SimStudy/Comparison_Estimation/Estimation_PM8_plot.png", 
       plot = plotPM8, bg = "white",unit = "px", width = 3900, height = 2800)
#----------------------polynomial estimation (10)----

plotPM10 <- plot_EstimationApproaches("darkorchid4","darkorchid",#
                                     poly_degree = 10, "Polynomial Model (Degree 10)", data)
plotPM10
ggsave("./Paper/Graphics/6_SimStudy/Comparison_Estimation/Estimation_PM10_plot.png", 
       plot = plotPM10, bg = "white",unit = "px", width = 3900, height = 2800)


#----------------------B-Spline------
x <- data$x
y <- data$y
a <- min(x) 
b <- max(x)
m <- 30 
l <- 3 
Z <- CreateBasis(z = x, a, b, m, l, quantile_based = FALSE)

modelB <- 
  EstimateSplines(
    x, y, 
    penalized = FALSE,
    knots = m, degree = l,
    init_method = "WLS",
    quantile_based = FALSE,
    trace = TRUE,
    knot_reduction = TRUE
  )

summary(modelB)
betas <- modelB$weights$location
B_weighted_Z_loc <- modelB$weighted_basis$location
plotB <-  PlotSplines(modelB, CI = TRUE,level = 0.95, legend = F, show_DGP = F)
plotB
ggsave("./Paper/Graphics/6_SimStudy/Comparison_Estimation/Estimation_B_plot.png", 
       plot = plotB, width = 3900, height = 2800, units = "px", bg = "white")
#----------------------P-Spline-----
modelP <-
  EstimateSplines(
    x, y, 
    penalized = TRUE,
    knots = m, degree = l,
    quantile_based = FALSE,
    init_method = "PWLS",
    lambda_criterion = "GAIC",
    trace = TRUE,
    knot_reduction = TRUE
  ) 
summary(modelP)

P_penweighted_Z_loc <- modelP$weighted_basis$location # Weighted Penalized Basis Matrix for mu
P_mu_hat <- fitted(modelP, "location") # P-Spline mu (predictions)
P_sigma_hat <- fitted(modelP, "scale")
plotP <-
  PlotSplines(
    modelP,
    CI = TRUE,
    level = 0.95,
    legend = F
  )
plotP
ggsave("./Paper/Graphics/6_SimStudy/Comparison_Estimation/Estimation_P_plot.png", 
       plot = plotP, width = 3900, height = 2800, units = "px", bg = "white")
#############################

combi_plot <- ggarrange(plotLM,plotPM8,plotB, plotP,
                        ncol = 2, nrow = 2)
combi_plot
ggsave("./Paper/Graphics/6_SimStudy/Comparison_Estimation/Estimation_combiplot.png",
       plot = combi_plot, width = 3900, height = 2800, units = "px", bg = "white")

#----------------------Polynomial Compare Model-----

combi_plot <- ggarrange(plotLM,plotPM2,plotPM4, plotPM10,
                        ncol = 1, nrow = 4)
combi_plot
ggsave("./Paper/Graphics/6_SimStudy/Comparison_Estimation/Estimation_combiplot.png",
       plot = combi_plot, width = 3900, height = 2800, units = "px", bg = "white")

#############################


RunEstimationApproaches <- 
  function(n_vec, n_sim = 40, poly_degree, params) {
    # Record start time for the simulation study
    start_time <- Sys.time()
    time_elapsed <- NA
    
    # Functions for calculating real values of mu and sigma:
    RealMu <- function(x, params) {
        mu <- GenerateData(x = x, params = params, sorted = TRUE,
                                         randomness = FALSE)$y
        return(mu)
      }
    RealSigma <- function(x, params) {
        sigma <- GenerateData(x = x, params = params, sorted = TRUE, 
                                            dgp_scale_only = TRUE, randomness = FALSE)$y
        return(sigma)
      }
    
    # Initialize a empty data frame to store metrics
    empty_metrics <- 
      data.frame(
        n = numeric(0)
      )
    
    empty_metrics$avg_bias_mu = numeric(0)
    empty_metrics$avg_ese_mu = numeric(0)
    empty_metrics$avg_mse_mu = numeric(0)
    empty_metrics$avg_bias_sigma = numeric(0)
    empty_metrics$avg_ese_sigma = numeric(0)
    empty_metrics$avg_mse_sigma = numeric(0)
    
    
    metrics_names <- colnames(empty_metrics)
    
    
    # Setting up main simulation function
    run_sim <- function(params, poly_degree, data) {
      
      # Save estimates for mu and sigma and append them to matrices
      while(TRUE) {
        # Generate data
        y <- data$y
        
        
          
          # Estimate linear Model ---
          model <- lmls(y ~ poly(x,poly_degree), ~x, data = data)
          summary_model <- summary(model)
          coefficients_summary <- coef(summary_model)
          
          x_values <- sort(data$x)
          
          mu_values <- numeric(length(x_values))
          sigma_values <- numeric(length(x_values))
          
          # Calculate mu and sigma for each x value
          #for (i in 1:length(x_values)) {
          # x_i <- x_values[i]
          # for (w in 1:poly_degree) {
          #   coefficients_summary$location
          # }
          # 
          # 
          # mu_values[i] <- coefficients_summary$location["(Intercept)"] + coefficients_summary$location["x"] * x_i
          # sigma_values[i] <- coefficients_summary$scale["(Intercept)"]
          #
          
          mu_values <- model$fitted$location
          sigma_values <- model$fitted$scale
          
        
        
        break
      } 
      
      
      output <- cbind(mu_values, sigma_values)
      return(output)
    }
    
    
    # There is only one function to look at
    
    if(is.na(time_elapsed)) {message("Starting simulation study...\n\n")}
    
    message("########################################")
    message(paste("Our function to estimate with different approaches (7):"))
    message("----------------------")
    
    # Initialize new empty metrics
    metrics <- empty_metrics
    
    # Generate a set of random function parameters; Setting seed for reproducability
    
    message(paste("Our Parameters for the choosen function:"))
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
      message(paste0(" Setting number of observations to ", n, " (n-vector: ", paste(n_vec, collapse = ", "), ")."))
      message(paste0(" Starting ", n_sim, " parallelized simulation runs.")) 
      
      # Initialize vector z with equidistant data points to analyze estimated and real value at given datapoints for x
      z <- seq(0, 25, length.out = n) # we stay with the interval [0, 25] throughout the whole simulation study
      
      data <- GenerateData(n = n, params = params, x = z, sorted = TRUE,
                           min = min(z), max =max(z))
      
      # Initialize metrics
      #metrics_B <- NULL
      #metrics_P <- NULL
      
      matrix_mu_values <- matrix(NA, nrow = n, ncol = n_sim)
      matrix_sigma_values <- matrix(NA, nrow = n, ncol = n_sim)
      
      
      # Get DGP function values vector for mu and sigma
      real_mu <- RealMu(z, params)
      real_sigma <- RealSigma(z, params)
      
      # Run predefined number of simulation runs per function and n value ----
      # Running parallelized runs independent. Seed does not depend on running device (workers) 
      #registerDoRNG(n)
      results <- foreach(run = 1:n_sim, .combine = "cbind") %dopar% run_sim( params, poly_degree, data)
      
      # Assign the extracted vector to the appropriate matrix column based on i
      matrix_mu_values <- results[, seq(1, dim(results)[2], by = 4)]
      matrix_sigma_values <-  results[, seq(2, dim(results)[2], by = 4)]
      
      # Bias vector for mu and sigma
      avg_mu <- rowMeans(matrix_mu_values)
      avg_sigma <- rowMeans(matrix_sigma_values)
      
      bias_mu <- avg_mu - real_mu
      bias_sigma <- avg_sigma - real_sigma
      
      # Calculate mean bias over all components of mu and sigma as well as Monte Carlo SE
      # One component of mu or sigma is one mu_i or sigma_i
      # Since we estimate vectors of parameters it makes sense to aggregate an overall bias over all estimates
      avg_bias_mu <- mean(bias_mu)
      avg_bias_sigma <- mean(bias_sigma)
      
      #avg_bias_B_mu_SE <- sqrt(1/(n*(n-n_sim))*sum(bias_B_mu - avg_bias_B_mu)^2)
      #avg_bias_B_sigma_SE <- sqrt(1/(n*(n-n_sim))*sum(bias_B_sigma - avg_bias_B_sigma)^2)
      
      
      # Empirical Standard Error vector for estimates of mu and sigma
      ese_mu <- sqrt(1/(n_sim - 1) * rowSums((matrix_mu_values  - avg_mu)^2))
      ese_sigma <- sqrt(1/(n_sim - 1) * rowSums((matrix_sigma_values - avg_sigma)^2))
      
      # Calculate mean ESE over all components of mu and sigma as well as Monte Carlo SE
      avg_ese_mu <- mean(ese_mu)
      avg_ese_sigma <- mean(ese_sigma)
      
      #avg_ese_B_mu_SE <- avg_ese_B_mu/sqrt(2*(n - n_sim))
      #avg_ese_B_sigma_SE <- avg_ese_B_sigma/sqrt(2*(n - n_sim))
      
      
      # MSE vector for mu and sigma
      mse_mu <- rowMeans((matrix_mu_values - real_mu)^2)
      mse_sigma <- rowMeans((matrix_sigma_values - real_sigma)^2)
      
      # Calculate mean MSE over all components of mu and sigma as well as Monte Carlo SE
      avg_mse_mu <- mean(mse_mu)
      avg_mse_sigma <- mean(mse_sigma)
      
      #avg_mse_B_mu_SE <- sqrt(1/(n * (n - n_sim)) * sum((mse_B_mu - avg_mse_B_mu)^2))
      #avg_mse_B_sigma_SE <- sqrt(1/(n * (n - n_sim)) * sum((mse_B_sigma - avg_mse_B_sigma)^2)) 
      
      # Save as vector
      metrics_R <- c(avg_bias_mu, 
                     avg_bias_sigma, 
                     avg_mse_mu, 
                     avg_mse_sigma, 
                     avg_ese_mu,
                     avg_ese_sigma
      )
      
      # Append mean metrics to metrics data frame per function
      newrow <- c(n, metrics_R)
      metrics <- rbind(metrics, newrow)
      
      message(" Done.")
      time_elapsed <- Sys.time() - start_time
      time_elapsed_seconds <- round(as.numeric(time_elapsed, unit = "secs") %% 60)
      time_elapsed_minutes <- floor(as.numeric(time_elapsed, unit = "mins"))
      
      message(paste0(" Time elapsed: [", time_elapsed_minutes, "m ", time_elapsed_seconds, "s]\n"))
    }
    
    
    # Store simulation parameters and results in attributes of metrics data frame
    attr(metrics, "DGP_parameters") <- params
    attr(metrics, "sim_runs") <- n_sim
    attr(metrics, "n_vec") <- n_vec
    attr(metrics, "estimation_approach") <- paste0(estimation_approach[1], ", degree: ", poly_degree)
    
    
    colnames(metrics) <- metrics_names
    # Assign metrics data frame to global environment
    #assign(
    #  paste0("metrics_func"),
    #  metrics,
    #  envir = .GlobalEnv
    #)
    
    
    message("\n")
    
    message("##################################")
    message("Simulation study complete...")
    
    # Calculate and display total time elapsed
    time_elapsed <- Sys.time() - start_time
    time_elapsed_seconds <- round(as.numeric(time_elapsed, unit = "secs") %% 60)
    time_elapsed_minutes <- floor(as.numeric(time_elapsed, unit = "mins"))
    message(paste0("Total time elapsed: [", time_elapsed_minutes, "m ", time_elapsed_seconds, "s]"))
    
    message("##################################")
    return(metrics)
  }

#############################


n_vec = c(50, 150,300,500,1000,2000)
estimation_approach = c("PM","B-Spline","P-Spline")
max_polydegree = 4
poly_degrees = c(1,4,8)
metrics_list <- list(metrics_func1, metrics_func5,metrics_func8,metrics_func9,
                     metrics_func10)

res_list <- vector(mode = 'list',length = 5)
names(res_list) <- c("metric1", "metric5","metric8","metric9","metric10")  
list_save <- vector(mode = 'list', length = length(poly_degrees))
names(list_save) <- c("degree1","degree4","degree8")#,"degree5","degree6","degree7","degree8")
for (i in 1:length(metrics_list)) {
for (poly_degree in poly_degrees) {
  params = attributes(metrics_list[[i]])$DGP_parameters
  message("########################################")
  message(paste0("---",estimation_approach[1]," degree: ", poly_degree,"--------"))
  message("########################################")
  list_save[[which(poly_degrees == poly_degree)]] <- RunEstimationApproaches(n_vec, n_sim = 40,
                                    poly_degree = poly_degree, params = params)
}
  res_list[[i]] <- list_save
}



res_list

#----------------------

latex_output_performance_measurement_poly <- function(res_list) {
  
  met_t2 <- list()
  met_t4 <- list()
  met_t8 <- list()
  
  result <- list()
  
  for(i in 1:length(res_list)) {
    if(i == 1) {
    latex_text2 = ""
    latex_text4 = ""
    latex_text8 = ""
    }
    met_data_degree2 <- as.data.frame(res_list[[i]]$degree2)%>% filter(n == 150 | n == 1000 | n == 2000) %>%
        select(n, avg_bias_mu, avg_ese_mu,avg_mse_mu)
    met_data_degree4 <- as.data.frame(res_list[[i]]$degree4)%>% filter(n == 150 | n == 1000 | n == 2000) %>%
      select(n, avg_bias_mu, avg_ese_mu,avg_mse_mu)
    met_data_degree8 <- as.data.frame(res_list[[i]]$degree8)%>% filter(n == 150 | n == 1000 | n == 2000) %>%
      select(n, avg_bias_mu, avg_ese_mu,avg_mse_mu)
    
    
    met_t2[[i]] <- t(met_data_degree2)
    met_t4[[i]] <- t(met_data_degree4)
    met_t8[[i]] <- t(met_data_degree8)
    
    latex_text2 <-
      paste0(latex_text2,
             i," & ", round(met_t2[[i]][2,1],2)," & ", round(met_t2[[i]][2,2],2)," & ", round(met_t2[[i]][2,3],2)," & ",
             round(met_t2[[i]][3,1],2)," & ", round(met_t2[[i]][3,2],2)," & ", round(met_t2[[i]][3,3],2)," & ",
             round(met_t2[[i]][4,1],2)," & ", round(met_t2[[i]][4,2],2)," & ", round(met_t2[[i]][4,3],2), " \\\\ ")
    latex_text4 <-
      paste0(latex_text4,
             i," & ", round(met_t4[[i]][2,1],2)," & ", round(met_t4[[i]][2,2],2)," & ", round(met_t4[[i]][2,3],2)," & ",
             round(met_t4[[i]][3,1],2)," & ", round(met_t4[[i]][3,2],2)," & ", round(met_t4[[i]][3,3],2)," & ",
             round(met_t4[[i]][4,1],2)," & ", round(met_t4[[i]][4,2],2)," & ", round(met_t4[[i]][4,3],2), " \\\\ ")
    latex_text8 <-
      paste0(latex_text8,
             i," & ", round(met_t8[[i]][2,1],2)," & ", round(met_t8[[i]][2,2],2)," & ", round(met_t8[[i]][2,3],2)," & ",
             round(met_t8[[i]][3,1],2)," & ", round(met_t8[[i]][3,2],2)," & ", round(met_t8[[i]][3,3],2)," & ",
             round(met_t8[[i]][4,1],2)," & ", round(met_t8[[i]][4,2],2)," & ", round(met_t8[[i]][4,3],2), " \\\\ ")
  }
    list_result <- list(latex_text2, latex_text4, latex_text8)
  return(list_result)
  
}

latex_output <- latex_output_performance_measurement_poly(res_list)
for(i in 1:length(latex_output)) {
  cat(latex_output[[i]], 
      file = paste(sep="","./Paper/Tables/PerformanceMeasurement/Performance_Measure_poly",i,".txt"))
}


#one_res <- RunEstimationApproaches(n_vec, n_sim = 40,poly_degree = 1)

#----------------------
# plot metric
plot_metric_estimation_approaches <-
  function(what, type, param, look_at, data) {
    ylab <-
      if (param == "mu") {
        substitute(what ~ "for" ~ hat(mu))
      } else if (param == "sigma") {
        substitute(what ~ "for" ~ hat(sigma))
      }
    
    plt <-
      ggplot(data, aes(
        x = n,
        y = look_at,
        color = "darkgreen",
      )) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      geom_line() +
      labs(
        title = paste0(
          "Change in ",
          what,
          " over n (Polynomial model of degree: ",
          type,")"
        ),
        x = "n",
        y = ylab
      ) +
      theme_minimal() +
      theme(legend.position="none")
    return(plt)
  }

#----------------------POly1----
poly_degree = 1
plot_metric_estimation_approaches("bias", type = poly_degree, 
                                  look_at = res_list[[2]]$degree1$avg_bias_mu,
                                  param = "mu", res_list[[2]]$degree1)
plot_metric_estimation_approaches("mse", type = poly_degree,
                                  look_at = res_list[[2]]$degree1$avg_mse_mu,
                                  param = "mu", res_list[[2]]$degree1)
plot_metric_estimation_approaches("ese", type = poly_degree, 
                                  look_at = res_list[[2]]$degree1$avg_ese_mu,
                                  param = "mu", data = res_list[[2]]$degree1)
#----------------------POLY4-----
poly_degree = 4
plot_metric_estimation_approaches("bias", type = poly_degree, 
                                  look_at = res_list[[2]]$degree4$avg_bias_mu,
                                  param = "mu", res_list[[2]]$degree4)
plot_metric_estimation_approaches("mse", type = poly_degree,
                                  look_at = res_list[[2]]$degree4$avg_mse_mu,
                                  param = "mu", res_list[[2]]$degree4)
plot_metric_estimation_approaches("ese", type = poly_degree, 
                                  look_at = res_list[[2]]$degree4$avg_ese_mu,
                                  param = "mu", data = res_list[[2]]$degree4)
#----------------------POLY8----
poly_degree = 8
plot_metric_estimation_approaches("bias", type = poly_degree, 
                                  look_at = res_list[[2]]$degree8$avg_bias_mu,
                                  param = "mu", res_list[[2]]$degree8)
plot_metric_estimation_approaches("mse", type = poly_degree,
                                  look_at = res_list[[2]]$degree8$avg_mse_mu,
                                  param = "mu", res_list[[2]]$degree8)
plot_metric_estimation_approaches("ese", type = poly_degree, 
                                  look_at = res_list[[2]]$degree8$avg_ese_mu,
                                  param = "mu", data = res_list[[2]]$degree8)
#############################

combined_data <- do.call(rbind, res_list[[2]]) #metric5
source_names <- rep(paste0("degree", c(1,4,8)), each = length(n_vec))
combined_data$Source <- factor(source_names)


compare_metrics <-
  function(what, param, data = combined_data) {
    
    interest <- data[, paste0("avg_",what,"_",param)]
    
    plt <-
      ggplot(data, aes(x = n, y = interest, col = Source) )+ #, fill = Source)) +
      geom_line(size = 0.8) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      labs(
        #title = title,
        legend = "Polyome mit Grad",
        x = "n",
        y = ""
      ) + 
      scale_color_manual(name = "Models", values = c("darkgreen","darkorchid1","darkorchid4","dodgerblue2","red")) +
      theme_minimal( )
    return(plt)
  }

#----------------------Polynomial comparison----

compare_metrics("bias","mu",combined_data)
compare_metrics("bias","sigma",combined_data)

compare_metrics("mse","mu",combined_data)
compare_metrics("mse","sigma",combined_data)

compare_metrics("ese","mu",combined_data)
compare_metrics("ese","sigma",combined_data)


#############################
#Combine with B and P-Spline


# Combine data for plotting
metrics_names <- ls(pattern = "^metrics_f")[(6)]
combined_data_spline <- do.call(rbind, lapply(metrics_names, get))
#source_names <- rep(paste0("Func", 1:5), each = nrow(get(metrics_names[1])))
source_names <- rep(paste0("Func", 1:length(metrics_names)), each = nrow(get(metrics_names[1])))
combined_data_spline$Source <- factor(source_names)
combined_data_Bspline <- combined_data_spline %>% select(n, avg_bias_B_mu, avg_ese_B_mu, avg_mse_B_mu, 
                                                         avg_bias_B_sigma, avg_ese_B_sigma, avg_mse_B_sigma, Source) %>%
                         mutate(Source = "BSpline") %>%
                         rename(avg_bias_mu = avg_bias_B_mu, 
                                avg_ese_mu = avg_ese_B_mu,
                                avg_mse_mu = avg_mse_B_mu, 
                                avg_bias_sigma = avg_bias_B_sigma, 
                                avg_ese_sigma = avg_ese_B_sigma, 
                                avg_mse_sigma = avg_mse_B_sigma)
combined_data_Pspline <- combined_data_spline %>% select(n, avg_bias_P_mu, avg_ese_P_mu, avg_mse_P_mu, 
                                                        avg_bias_P_sigma, avg_ese_P_sigma, avg_mse_P_sigma, Source)%>%
                         mutate(Source = "PSpline")%>%
                         rename(avg_bias_mu = avg_bias_P_mu, 
                                avg_ese_mu = avg_ese_P_mu,
                                avg_mse_mu = avg_mse_P_mu, 
                                avg_bias_sigma = avg_bias_P_sigma, 
                                avg_ese_sigma = avg_ese_P_sigma, 
                                avg_mse_sigma = avg_mse_P_sigma)

combined_data_BPdegree <- rbind(combined_data,combined_data_Bspline,combined_data_Pspline)

compare_metrics("bias","mu",combined_data_BPdegree)
compare_metrics("bias","sigma",combined_data_BPdegree)

compare_metrics("mse","mu",combined_data_BPdegree)
compare_metrics("mse","sigma",combined_data_BPdegree)

compare_metrics("ese","mu",combined_data_BPdegree)
compare_metrics("ese","sigma",combined_data_BPdegree)

#############################PLOT Compare######
title1 <- ggdraw() + draw_label(substitute(bold("Location (" * mu * ")")), fontface = 'bold', size = 16) 
title2 <- ggdraw() + draw_label(substitute(bold("Scale (" * sigma * ")")), fontface = 'bold', size = 16) 
title3 <- ggdraw() + draw_label("Bias", fontface = 'bold', size = 16, angle = 90) 
title4 <- ggdraw() + draw_label("ESE", fontface = 'bold', size = 16, angle = 90) 
title5 <- ggdraw() + draw_label("MSE", fontface = 'bold', size = 16, angle = 90) 
empty_plot <- ggplot() + theme_void()
legend <- get_legend(
  compare_metrics("bias","mu",combined_data_BPdegree) + 
    theme(legend.text = element_text(size = 12), 
          legend.key.size = unit(1, "cm"), 
          #legend.margin = margin(1, 2000, 1, 2000), 
          legend.box = "horizontal",
          legend.direction = "horizontal") +
    guides(color = guide_legend(override.aes = list(lwd = 1.1)))
  
)
plot(legend)

figure <- 
  ggarrange(
    empty_plot, title1, empty_plot, title2,
    title3, compare_metrics("bias","mu",combined_data_BPdegree), empty_plot, compare_metrics("bias", "sigma",combined_data_BPdegree),
    title4, compare_metrics("ese", "mu",combined_data_BPdegree), empty_plot, compare_metrics("ese", "sigma",combined_data_BPdegree),
    title5, compare_metrics("mse", "mu",combined_data_BPdegree), empty_plot, compare_metrics("mse", "sigma",combined_data_BPdegree),
    ncol = 4, nrow = 4, 
    common.legend = TRUE,
    legend.grob = legend,
    legend = "bottom",
    widths = c(0.1, 1, 0.05, 1),
    heights = c(0.3, 1, 1, 1)
  )
figure <-
  annotate_figure(figure, 
                  top = text_grob("Performance measurements for different models",
                                  face = "bold", size = 22)
  )
figure

ggsave("./Paper/Graphics/6_Simstudy/PerformanceMeasurements/performance_estimation_approaches.png", 
       plot = figure, width = 2800, height = 3100, units = "px", bg = "white")

#############################

# latex table output

f <- combined_data_BPdegree %>% filter(n == 150 | n == 1000 | n == 2000)

#mu
latex_model_mu = ""
list <- c("Linear", "Polynomial (deg. 4)", "Polynomial (deg. 8)", "B-Spline", "P-Spline")
for(i in 0:4) {
  latex_model_mu <- paste0(latex_model_mu, list[i+1], " &")
  latex_model_mu <- paste0(latex_model_mu,"& ", round(f[1+3*i,(2)],2), " & ", round(f[2+3*i,(2)],2), " & ", round(f[3+3*i,(2)],2) )
  latex_model_mu <- paste0(latex_model_mu, " & ", round(f[1+3*i,(3)],2), " & ", round(f[2+3*i,(3)],2), " & ", round(f[3+3*i,(3)],2) )
  latex_model_mu <- paste0(latex_model_mu, " & ", round(f[1+3*i,(4)],2), " & ", round(f[2+3*i,(4)],2), " & ", round(f[3+3*i,(4)],2), "\\" )
}
latex_model_mu

#sigma
latex_model_sig = ""
for(i in 0:4) {
  latex_model_sig <- paste0(latex_model_sig, list[i+1], " &")
  latex_model_sig <- paste0(latex_model_sig,"& ", round(f[1+3*i,(2+3)],2), " & ", round(f[2+3*i,(2+3)],2), " & ", round(f[3+3*i,(2+3)],2) )
  latex_model_sig <- paste0(latex_model_sig, " & ", round(f[1+3*i,(3+3)],2), " & ", round(f[2+3*i,(3+3)],2), " & ", round(f[3+3*i,(3+3)],2) )
  latex_model_sig <- paste0(latex_model_sig, " & ", round(f[1+3*i,(4+3)],2), " & ", round(f[2+3*i,(4+3)],2), " & ", round(f[3+3*i,(4+3)],2), "\\" )
}  
latex_model_sig
