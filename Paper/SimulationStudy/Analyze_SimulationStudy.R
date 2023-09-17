############################################
# Visualize the performance measures:
# Plotting metrics value (y-axis) over different n (x- axis) (One plot per metric)----
############################################

library(dplyr)
library(ggplot2)
library(ggpubr)
library(cowplot)

## Load metrics
metrics_data <- list.files("./Paper/SimulationStudy/MetricsData/result_2023-09-16_1231", 
                           pattern = "^metrics_func", full.names = TRUE)
for (i in 1:length(metrics_data)) {
  assign(
    tools::file_path_sans_ext(basename(metrics_data))[i],
    readRDS(metrics_data[i])
  )
}


# Combine data for plotting
metrics_names <- ls(pattern = "^metrics_f")
combined_data <- do.call(rbind, lapply(metrics_names, get))
source_names <- rep(paste0("Func", 1:length(metrics_names)), each = nrow(get(metrics_names[1])))
combined_data$Source <- factor(source_names)

# Plot Function for plotting metrics vs. n:
plot_metric <-
  function(what, type, param, data = combined_data) {
    metric <- paste0("avg_", what, "_", type, "_", param)
    ylab <-
      if (param == "mu") {
        substitute(what ~ "for" ~ hat(mu))
      } else if (param == "sigma") {
        substitute(what ~ "for" ~ hat(sigma))
      }

    plt <-
        ggplot(data, aes(
        x = n,
        y = get(metric),
        color = factor(Source)
        )) +
        geom_hline(yintercept = 0, linetype = "dashed") +
        geom_line() +
        labs(
          color = "Function",
          title = paste0(
            "Change in ",
            what,
            " over n (",
            type,
            "-Spline estimation for ",
            param,
            ")"
          ),
          x = "n",
          y = ylab
        ) +
        theme_minimal()
    return(plt)
  }

# Plot Function for comparing B- with P-Spline:
compare_metrics <-
  function(what, param, data = combined_data) {
    
    #ylab <-
    #  if (param == "mu") {
    #    substitute(what ~ "for" ~ hat(mu))
    #  } else if (param == "sigma") {
    #    substitute(what ~ "for" ~ hat(sigma))
    #  }
    #
    #ylab <-
    #  toupper(what)
    title <- 
      if (param == "mu") {
        substitute(
          "Performance of B-Spline vs. P-Spline in terms of" ~
          what ~ "for" ~ hat(mu)
        )
      } else if (param == "sigma") {
        substitute(
          "Performance of B-Spline vs. P-Spline in terms of" ~
            what ~ "for" ~ hat(sigma)
        )
      }
    
    metrics_B <- paste0("avg_", what, "_B_", param)
    metrics_P <- paste0("avg_", what, "_P_", param)
    
    plt <-
      ggplot(data, aes(x = n, fill = Source)) +
        geom_hline(yintercept = 0, linetype = "dashed") +
        geom_line(aes(y = get(metrics_B), colour = "B-Spline"), lwd = 0.4, alpha = 0.8) +
        geom_line(aes(y = get(metrics_P), colour = "P-Spline"), lwd = 0.4, alpha = 0.8) +
        labs(
          #linetype = "Function",
          #color = "Spline type",
          color = "",
          #title = title,
          x = "n",
          #y = ylab,
          y = ""
        ) +
        scale_color_manual(
          breaks = c("B-Spline", "P-Spline"),
          values = c("dodgerblue2", "red")
        ) +
        theme_minimal()
    return(plt)
  }


####################
### B-Spline Mu
####################
# MSE
plot_metric("mse", "B", "mu")
# Bias
plot_metric("bias", "B", "mu")
# ESE
plot_metric("ese", "B", "mu")

####################
### P-Spline Mu
####################
# MSE
plot_metric("mse", "P", "mu")
# Bias
plot_metric("bias", "P", "mu")
# ESE
plot_metric("ese", "P", "mu")


####################
### B-Spline Sigma
####################
# MSE
plot_metric("mse", "B", "sigma")
# Bias
plot_metric("bias", "B", "sigma")
# ESE
plot_metric("ese", "B", "sigma")

####################
### P-Spline Sigma
####################
# MSE
plot_metric("mse", "P", "sigma")
# Bias
plot_metric("bias", "P", "sigma")
# ESE
plot_metric("ese", "P", "sigma")



############################
### Compare B- and P-Spline
### Estimation of Mu
############################
# MSE
compare_metrics("mse", "mu")
# Bias
compare_metrics("bias", "mu")
# ESE
compare_metrics("ese", "mu")

############################
### Compare B- and P-Spline
### Estimation of Sigma
############################
# MSE
compare_metrics("mse", "sigma")
# Bias
compare_metrics("bias", "sigma")
# ESE
compare_metrics("ese", "sigma")

############################# combine different plots-----

title1 <- ggdraw() + draw_label(substitute(bold("Location (" * mu * ")")), fontface = 'bold', size = 16) 
title2 <- ggdraw() + draw_label(substitute(bold("Scale (" * sigma * ")")), fontface = 'bold', size = 16) 
title3 <- ggdraw() + draw_label("Bias", fontface = 'bold', size = 16, angle = 90) 
title4 <- ggdraw() + draw_label("ESE", fontface = 'bold', size = 16, angle = 90) 
title5 <- ggdraw() + draw_label("MSE", fontface = 'bold', size = 16, angle = 90) 
empty_plot <- ggplot() + theme_void()
legend <- get_legend(
  compare_metrics("bias", "mu") + 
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
    title3, compare_metrics("bias", "mu"), empty_plot, compare_metrics("bias", "sigma"),
    title4, compare_metrics("ese", "mu"), empty_plot, compare_metrics("ese", "sigma"),
    title5, compare_metrics("mse", "mu"), empty_plot, compare_metrics("mse", "sigma"),
    ncol = 4, nrow = 4, 
    common.legend = TRUE,
    legend.grob = legend,
    legend = "bottom",
    widths = c(0.1, 1, 0.05, 1),
    heights = c(0.3, 1, 1, 1)
    )
figure <-
  annotate_figure(figure, 
                top = text_grob("Performance measurements for B- and P-Splines",
                face = "bold", size = 22)
                )
figure

ggsave("./Paper/Graphics/5_Simstudy/PerformanceMeasurements/performance_sigma_mu_B_P.png", 
       plot = figure, width = 2800, height = 3100, units = "px", bg = "white")

############################# analyse the metrices and latex output------
metarray <- list(metrics_func1,metrics_func2,metrics_func3,metrics_func4,
      metrics_func5,metrics_func6,metrics_func7,metrics_func8,
      metrics_func9,metrics_func10)

#generate the Output for the latex file
# 100,800,1500
#bias, ese,mse
# mu or sigma

latex_output_performance_measurement <- function(interest) {
  
for(i in 1:length(metarray)) {
  if(i == 1) {
    latex_text = ""
  }
  
  if(interest == "P_mu") {
    met_data <- as.data.frame(metarray[[i]])%>% filter(n == 100 | n == 800 | n == 1500) %>%
      select(n, avg_bias_P_mu, avg_ese_P_mu,avg_mse_P_mu)
  } 
  else if( interest == "B_mu"){
    met_data <- as.data.frame(metarray[[i]])%>% filter(n == 100 | n == 800 | n == 1500) %>%
      select(n, avg_bias_B_mu, avg_ese_B_mu,avg_mse_B_mu)
  }
  else if (interest == "P_sigma") {
    met_data <- as.data.frame(metarray[[i]])%>% filter(n == 100 | n == 800 | n == 1500) %>%
      select(n, avg_bias_P_sigma, avg_ese_P_sigma,avg_mse_P_sigma)
  }
  else if (interest == "B_sigma") {
    met_data <- as.data.frame(metarray[[i]])%>% filter(n == 100 | n == 800 | n == 1500) %>%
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
    file = paste(sep="","./Paper/PerformanceMeasurement/performance_measurement_",interest,".txt"))
}

#############################
#############################
############################# Compare different estimation approaches------

set.seed(4)
data <- GenerateData(params = attributes(metrics_func7)$DGP_parameters, n = 500,
                     randomness = TRUE,
                     min = 0, max = 25)
PlotSplines(data)
#----------------------lm----

summary(lm(y ~ x, data))

plotLM <- PlotSplines(data) +
  geom_smooth(aes(data$x,data$y),fill = "lightgreen", col = "darkgreen",method='lm') + 
  labs(title = "Linear Model")
ggsave("./Paper/Graphics/Comparison_Estimation/Estimation_LM_plot.png", 
       plot = plotLM, width = 3900, height = 3100, units = "px", bg = "white")

#----------------------polynomial estimation (2)-----

summary(lm(y ~ x + x^2, data))

plotPM2 <- PlotSplines(data) +
  geom_smooth(aes(data$x,data$y),method='lm',formula = y ~ poly(x,2)) + 
  labs(title = "Polynomial Model (2)")
ggsave("./Paper/Graphics/Comparison_Estimation/Estimation_PM2_plot.png", 
       plot = plotPM2, width = 3900, height = 3100, units = "px", bg = "white")
#----------------------polynomial estimation (4)-----

summary(lm(y ~ x+x^2+x^3+x^4, data))

plotPM4 <- PlotSplines(data) +
  geom_smooth(aes(data$x,data$y),fill = "darkorchid1",col = "darkorchid4", method='lm',formula = y ~ poly(x,4)) + 
  labs(title = "Polynomial Model (4)")
ggsave("./Paper/Graphics/Comparison_Estimation/Estimation_PM4_plot.png", 
       plot = plotPM4, width = 3900, height = 3100, units = "px", bg = "white")

#----------------------polynomial estimation (3)----

summary(lm(y ~ x+x^2+x^3, data))

plotPM3 <- PlotSplines(data) +
  geom_smooth(aes(data$x,data$y),method='lm',formula = y ~ poly(x,3)) + 
  labs(title = "Polynomial Model (3)")
ggsave("./Paper/Graphics/Comparison_Estimation/Estimation_PM3_plot.png", 
       plot = plotPM3, width = 3900, height = 3100, units = "px", bg = "white")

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
plotB <-  PlotSplines(modelB, CI = TRUE,level = 0.95, legend = F, show_DGP = F,)
plotB
ggsave("./Paper/Graphics/Comparison_Estimation/Estimation_B_plot.png", 
       plot = plotB, width = 3900, height = 3100, units = "px", bg = "white")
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
ggsave("./Paper/Graphics/Comparison_Estimation/Estimation_P_plot.png", 
       plot = plotP, width = 3900, height = 3100, units = "px", bg = "white")
#############################

combi_plot <- ggarrange(plotLM,plotPM3,plotB, plotP,
         ncol = 2, nrow = 2)

ggsave("./Paper/Graphics/Comparison_Estimation/Estimation_combiplot2.png", , 
       plot = combi_plot, width = 2800, height = 3100, units = "px", bg = "white")

#############################
install.packages("foreach")
library(foreach)

RunEstimationApproaches <- 
  function(z, m, l, d, n_vec, n_sim = 400, study_B = TRUE, study_P = TRUE, estimate) {
    # Record start time for the simulation study
    start_time <- Sys.time()
    time_elapsed <- NA
    
    # Input validation
    if(!(study_B | study_P)) 
      {stop("One of \"study_B\" or \"study_P\" must be TRUE.")}
    
    # Functions for calculating real values of mu and sigma:
    RealMu <- 
      function(x, params) {
        mu <- asp23pSpline::GenerateData(x = x, params = params, #sorted = TRUE, 
                                         randomness = FALSE)$y
        return(mu)
      }
    RealSigma <- 
      function(x, params) {
        sigma <- asp23pSpline::GenerateData(x = x, params = params, #sorted = TRUE, 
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
    run_sim <- function(z, params, m, l, estimate) {
      
      while(TRUE) {
        # Generate data
        y <- data$y
        
        # Estimate Linear Model ----
        if(estimate  == "LM")  {
        
        # Estimate linear Model ---
          model <- lm(y ~ x, data = data)
          summary_model <- summary(model)
          coefficients_summary <- coef(summary_model)
          
          x_values <- sort(data$x)
          
          mu_values <- numeric(length(x_values))
          sigma_values <- numeric(length(x_values))
          
          # Calculate mu and sigma for each x value
          for (i in 1:length(x_values)) {
            x_i <- x_values[i]
            mu_values[i] <- coefficients_summary["(Intercept)", "Estimate"] + coefficients_summary["x", "Estimate"] * x_i
            sigma_values[i] <- coefficients_summary["(Intercept)", "Std. Error"]
          }
        }
        
        # Estimate Polynomial Model (2)----
        if(estimate  == "PM2")  {
          
          model <- lm(y ~ poly(x,2), data = data)
          summary_model <- summary(model)
          coefficients_summary <- coef(summary_model)
          
          x_values <- sort(data$x)
          
          mu_values <- numeric(length(x_values))
          sigma_values <- numeric(length(x_values))
          
          # Calculate mu and sigma for each x value
          for (i in 1:length(x_values)) {
            x_i <- x_values[i]
            mu_values[i] <- coefficients_summary["(Intercept)", "Estimate"] + coefficients_summary["x", "Estimate"] * x_i
            sigma_values[i] <- coefficients_summary["(Intercept)", "Std. Error"]
          }
        }
        
        # Estimate Polynomial Model (3)----
        if(estimate  == "PM3")  {
          
          model <- lm(y ~ poly(x,3), data = data)
          summary_model <- summary(model)
          coefficients_summary <- coef(summary_model)
          
          x_values <- sort(data$x)
          
          mu_values <- numeric(length(x_values))
          sigma_values <- numeric(length(x_values))
          
          # Calculate mu and sigma for each x value
          for (i in 1:length(x_values)) {
            x_i <- x_values[i]
            mu_values[i] <- coefficients_summary["(Intercept)", "Estimate"] + coefficients_summary["x", "Estimate"] * x_i
            sigma_values[i] <- coefficients_summary["(Intercept)", "Std. Error"]
          }
        }
        
        # Estimate Polynomial Model (4)----
        if(estimate  == "PM4")  {
          
          model <- lm(y ~ poly(x,4), data = data)
          summary_model <- summary(model)
          coefficients_summary <- coef(summary_model)
          
          x_values <- sort(data$x)
          
          mu_values <- numeric(length(x_values))
          sigma_values <- numeric(length(x_values))
          
          # Calculate mu and sigma for each x value
          for (i in 1:length(x_values)) {
            x_i <- x_values[i]
            mu_values[i] <- coefficients_summary["(Intercept)", "Estimate"] + coefficients_summary["x", "Estimate"] * x_i
            sigma_values[i] <- coefficients_summary["(Intercept)", "Std. Error"]
          }
        }
        
        # Estimate P-Spline ----
        if(estimate == "P-Spline") {
          modelP <-
            try({
              asp23pSpline::EstimateSplines(
                z, y, 
                knots = m, degree = l,
                penalized = TRUE,
                quantile_based = FALSE,
                init_method = "WLS",
                lambda_criterion = "GAIC",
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
        if(estimate == "B-Spline") {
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
        mu_values <- modelB$fitted$location
        # Sigma
        sigma_values <- modelB$fitted$scale
      }
      
      if(study_P) {
        # Mu
        mu_values <- modelP$fitted$location
        # Sigma
        sigma_values <- modelP$fitted$scale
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
        message(paste0(" Setting number of observations to ", n, " (n-vector: ", paste(n_vec, collapse = ", "), ")."))
        message(paste0(" Starting ", n_sim, " parallelized simulation runs.")) 
        
        # Initialize vector z with equidistant data points to analyze estimated and real value at given datapoints for x
        z <- seq(0, 25, length.out = n) # we stay with the interval [0, 25] throughout the whole simulation study
        
        # Initialize metrics
        metrics_B <- NULL
        metrics_P <- NULL
        
        matrix_mu_values <- matrix(NA, nrow = n, ncol = n_sim)
        matrix_sigma_values <- matrix(NA, nrow = n, ncol = n_sim)
        
        
        # Get DGP function values vector for mu and sigma
        real_mu <- RealMu(z, params)
        real_sigma <- RealSigma(z, params)
        
        # Run predefined number of simulation runs per function and n value ----
        # Running parallelized runs independent. Seed does not depend on running device (workers) 
        #registerDoRNG(n)
        results <- foreach(run = 1:n_sim, .combine = "cbind") %dopar% run_sim(z, params, m, l, estimate)
        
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
        ese_mu <- sqrt(1/(n_sim - 1) * rowSums((matrix_mu_values   - avg_mu)^2))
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
      attr(metrics, "n_vec") <- n_vec
      
      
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

# Spline parameters 
m <- 30
l <- 3 
d <- m + l - 1
#----------------------
z = data$x
study_P = TRUE
study_B = TRUE
n_vec = c(50, 100, 250, 500, 800, 1200, 1500)
simulation_runs = 400
n_functions = 1
params = attributes(metrics_func7)$DGP_parameters
estimation_approach = c("LM","PM2","PM2","PM3","PM4","B-Spline","P-Spline")


# Run simulation study with parallelization ----
n_cores <- detectCores()
cl <- makeCluster(n_cores)
registerDoParallel(cl)

save <- RunEstimationApproaches(z, m, l, d, n_vec, n_sim = 10, study_B, study_P, estimation_approach[1])

beep(3)
Sys.sleep(3)
beep(4)

env <- foreach:::.foreachGlobals
rm(list=ls(name=env), pos=env)
stopCluster(cl)




