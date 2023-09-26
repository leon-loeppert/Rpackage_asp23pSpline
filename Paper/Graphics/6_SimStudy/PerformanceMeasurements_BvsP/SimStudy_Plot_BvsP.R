############################################
# Visualize the performance measures:
# Plotting metrics value (y-axis) over different n (x- axis) (One plot per metric)----
############################################


library(dplyr)
library(ggplot2)
library(ggpubr)
library(cowplot)
rm(list = ls())

## Load metrics
metrics_data <- list.files("./Paper/SimulationStudy/MetricsData/result_2023-09-25_0815", 
                           pattern = "^metrics_func", full.names = TRUE)
for (i in 1:length(metrics_data)) {
  assign(
    tools::file_path_sans_ext(basename(metrics_data))[i],
    readRDS(metrics_data[i])
  )
}


# Combine data for plotting
metrics_names <- ls(pattern = "^metrics_f")
metrics_names[11] <- metrics_names[2]
metrics_names <- metrics_names[-2]
combined_data <- do.call(rbind, lapply(metrics_names, get))
#source_names <- rep(paste0("Func", 1:5), each = nrow(get(metrics_names[1])))
source_names <- rep(1:length(metrics_names), each = nrow(get(metrics_names[1])))
combined_data$Source <- factor(source_names)

# Filter functions
#selected_functions <- 1:10
selected_functions <- c(3, 4, 5, 7, 9)
combined_data <-
  combined_data %>% 
  filter(
    Source %in% selected_functions
    )

combined_data$Source <- factor(rep(1:length(selected_functions), each = nrow(combined_data)/length(selected_functions)))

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
        geom_line(lwd = 1.5) +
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
          "Performance of B-Spline vs. P-Spline regarding estimation of" ~
          what ~ "for" ~ hat(mu)
        )
      } else if (param == "sigma") {
        substitute(
          "Performance of B-Spline vs. P-Spline regarding estimation of" ~
            what ~ "for" ~ hat(sigma)
        )
      }
    
    metrics_B <- paste0("avg_", what, "_B_", param)
    metrics_P <- paste0("avg_", what, "_P_", param)
    
    plt <-
      ggplot(data, aes(x = n, linetype = Source)) +
        geom_hline(yintercept = 0, linetype = "dashed") +
        geom_line(aes(y = get(metrics_B), colour = "B-Spline"), lwd = 0.6, alpha = 0.8) +
        geom_line(aes(y = get(metrics_P), colour = "P-Spline"), lwd = 0.6, alpha = 0.8) +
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
        #theme(legend.box = "vertical") + 
        theme_minimal() #+
        #guides(linetype = "Function")
    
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



## combine different plots -----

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
          legend.box = "vertical",
          legend.position = "bottom",
          legend.direction = "horizontal",
          legend.margin=unit(0.1, "cm"),
          legend.title = element_text(size = 12)) +
    guides(color = guide_legend(override.aes = list(lwd = 1.1))
           ) +
    labs(linetype = "Function")
    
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
                top = text_grob("Performance Measurements for B- vs. P-Splines",
                face = "bold", size = 22)
                )
figure

ggsave("./Paper/Graphics/6_Simstudy/PerformanceMeasurements_BvsP/performance_sigma_mu_B_P.png", 
       plot = figure, width = 9, height = 11, units = "in", bg = "white")

