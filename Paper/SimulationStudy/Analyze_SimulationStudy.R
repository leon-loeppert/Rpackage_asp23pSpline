############################################
# Visualize the performance measures:
# Plotting metrics value (y-axis) over different n (x- axis) (One plot per metric)----
############################################

library(dplyr)
library(ggplot2)
library(ggpubr)

## Load metrics
metrics_data <- list.files("./Paper/SimulationStudy/MetricsData/result_2023-09-13_2131", 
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
    
    metrics_B <- paste0("avg_", what, "_B_", param)
    metrics_P <- paste0("avg_", what, "_P_", param)
    
    ggplot(data, aes(x = n, fill = Source)) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      geom_line(aes(y = get(metrics_B), colour = "B-Spline")) +
      geom_line(aes(y = get(metrics_P), colour = "P-Spline")) +
      labs(
        #linetype = "Function",
        color = "Spline type",
        #title = title,
        x = "n",
        y = ylab
      ) +
      scale_color_manual(
        breaks = c("B-Spline", "P-Spline"),
        values = c("blue", "red")
      )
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

#############################
#combine different plots

figure <- ggarrange(compare_metrics("mse", "mu"),
                    compare_metrics("bias", "mu"),
                    compare_metrics("ese", "mu"),
                    compare_metrics("mse", "sigma"),
                    compare_metrics("bias", "sigma"),
                    compare_metrics("ese", "sigma"),
                    ncol = 2, nrow = 3, 
                    common.legend = TRUE,
                    legend = "bottom")
annotate_figure(figure, 
                top = text_grob("Performance measurements of B- and P-Splines")
                )
figure

#############################
# analyse the metrices

met_data <- metrics_func1%>% filter(n == 100 | n == 800 | n == 1500) %>%
  select(n, avg_bias_P_mu, avg_ese_P_mu,avg_mse_P_mu)
t(met_data)
