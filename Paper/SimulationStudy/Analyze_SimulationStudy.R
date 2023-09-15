############################################
# Visualize the performance measures:
# Plotting metrics value (y-axis) over different n (x- axis) (One plot per metric)----
############################################

library(dplyr)
library(ggplot2)
library(ggpubr)
library(cowplot)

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
      ) +
      theme_minimal()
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
    
    ggplot(data, aes(x = n, fill = Source)) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      geom_line(aes(y = get(metrics_B), colour = "B-Spline"), lwd = 0.4, alpha = 0.7) +
      geom_line(aes(y = get(metrics_P), colour = "P-Spline"), lwd = 0.4, alpha = 0.7) +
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

title1 <- ggdraw() + draw_label(expression(bold(mu)), fontface = 'bold', size = 16) 
title2 <- ggdraw() + draw_label(expression(bold(sigma)), fontface = 'bold', size = 16) 
title3 <- ggdraw() + draw_label("Bias", fontface = 'bold', size = 16) 
title4 <- ggdraw() + draw_label("ESE", fontface = 'bold', size = 16) 
title5 <- ggdraw() + draw_label("MSE", fontface = 'bold', size = 16) 
empty_plot <- ggplot() + theme_void()

figure <- 
  ggarrange(
    empty_plot, title1, empty_plot, title2,
    title3, compare_metrics("bias", "mu"), empty_plot, compare_metrics("bias", "sigma"),
    title4, compare_metrics("ese", "mu"), empty_plot, compare_metrics("ese", "sigma"),
    title5, compare_metrics("mse", "mu"), empty_plot, compare_metrics("mse", "sigma"),
    ncol = 4, nrow = 4, 
    common.legend = TRUE,
    legend = "bottom",
    widths = c(0.15, 1, 0.05, 1),
    heights = c(0.3, 1, 1, 1)
    )
figure <-
  annotate_figure(figure, 
                top = text_grob("Performance measurements for B- and P-Splines",
                face = "bold", size = 22)
                )
figure

ggsave("./Paper/Graphics/5_Simstudy/PerformanceMeasurements/performance_sigma_mu_B_P.png", 
       plot = figure, width = 3400, height = 2500, units = "px", bg = "white")

#############################
# analyse the metrices

met_data <- metrics_func1%>% filter(n == 100 | n == 800 | n == 1500) %>%
  select(n, avg_bias_P_mu, avg_ese_P_mu,avg_mse_P_mu)
t(met_data)
