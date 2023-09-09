#############################
# Visualize the performance measurements:
# Plotting metrics value (y-axis) over different n (x- axis) (One plot per metric)----
library(dplyr)
# Load metrics
metrics_func1 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func1.rds")
metrics_func2 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func2.rds")
metrics_func3 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func3.rds")
metrics_func4 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func4.rds")
metrics_func5 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func5.rds")
metrics_func6 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func6.rds")
metrics_func7 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func7.rds")
metrics_func8 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func8.rds")
metrics_func9 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func9.rds")
metrics_func10 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func10.rds")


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

    ggplot(data, aes(
      x = n,
      y = get(metric),
      color = factor(Source)
    )) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      geom_line() +
      labs(
        colour = "Function",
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
      )
  }

# Plot Function for comparing B- with P-Spline:
compare_metrics <-
  function(what, param, data = combined_data) {
    
    ylab <-
      if (param == "mu") {
        substitute(what ~ "for" ~ hat(mu))
      } else if (param == "sigma") {
        substitute(what ~ "for" ~ hat(sigma))
      }
    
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
    
    metrics_B <- paste0("avg_", what, "_B_", parameter)
    metrics_P <- paste0("avg_", what, "_P_", parameter)
    
    ggplot(data, aes(x = n, linetype = factor(Source))) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      geom_line(aes(y = get(metrics_B), colour = "B")) +
      geom_line(aes(y = get(metrics_P), colour = "P")) +
      labs(
        linetype = "Function",
        title = title,
        x = "n",
        y = ylab
      ) +
      scale_color_manual(
        breaks = c("B", "P"),
        values = c("blue", "red"),
        guide = "none"
      )
  }


####################
### B-Spline Mu
####################
spline_type <- "B"
parameter <- "mu"
# MSE
plot_metric("mse", "B", "mu")
# Bias
plot_metric("bias", "B", "mu")
# ESD
plot_metric("esd", "B", "mu")

####################
### P-Spline Mu
####################
# MSE
plot_metric("mse", "P", "mu")
# Bias
plot_metric("bias", "P", "mu")
# ESD
plot_metric("esd", "P", "mu")


####################
### B-Spline Sigma
####################
# MSE
plot_metric("mse", "B", "sigma")
# Bias
plot_metric("bias", "B", "sigma")
# ESD
plot_metric("esd", "B", "sigma")

####################
### P-Spline Sigma
####################
# MSE
plot_metric("mse", "P", "sigma")
# Bias
plot_metric("bias", "P", "sigma")
# ESD
plot_metric("esd", "P", "sigma")



############################
### Compare B- and P-Spline
### Estimation of Mu
############################
# MSE
compare_metrics("mse", "mu")
# Bias
compare_metrics("bias", "mu")
# ESD
compare_metrics("esd", "mu")

############################
### Compare B- and P-Spline
### Estimation of Sigma
############################
# MSE
compare_metrics("mse", "sigma")
# Bias
compare_metrics("bias", "sigma")
# ESD
compare_metrics("esd", "sigma")
