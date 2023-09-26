############################################
# Visualize the performance measures for different estimation approaches
# Plotting metrics value (y-axis) over different n (x- axis) (One plot per metric)----
############################################


library(dplyr)
library(ggplot2)
library(ggpubr)
library(cowplot)
rm(list = ls())

## Load metrics
metrics_data <- list.files("./Paper/SimulationStudy/MetricsDataCompareApproach/result_2023-09-26_0909", 
                           pattern = "^fits_func", full.names = TRUE)
for (i in 1:length(metrics_data)) {
  assign(
    tools::file_path_sans_ext(basename(metrics_data))[i],
    readRDS(metrics_data[i])
  )
}


# Combine data for plotting
fits_names <- ls(pattern = "^fits_f")
combined_data <- do.call(rbind, lapply(fits_names, get))
#source_names <- rep(paste0("Func", 1:5), each = nrow(get(fits_names[1])))
source_names <- rep(1:length(fits_names), each = nrow(get(fits_names[1])))
combined_data$Source <- factor(source_names)

# Filter functions
selected_functions <- c(3) # entspricht funtkion 6
combined_data <-
  combined_data %>% 
  filter(
    Source %in% selected_functions
  )
combined_data$Source <- factor(rep(seq_along(selected_functions), each = nrow(get(metrics_names[1]))))

# Remove linear approahces
#combined_data <- combined_data[, c(1, 8:length(combined_data))]

# Filter n != 50 
combined_data <-
  combined_data %>% 
  filter(n != 50)


# Plot Function for comparing B- with P-Spline:
compare_metrics <-
  function(what, param, data = combined_data) {
    title <- 
      if (param == "mu") {
        substitute(
          "Performance of different approaches regarding estimation of" ~
            what ~ "for" ~ hat(mu)
        )
      } else if (param == "sigma") {
        substitute(
          "Performances of different approaches regarding estimation of" ~
            what ~ "for" ~ hat(sigma)
        )
      }
    
    metrics_lin <- paste0("avg_", what, "_lin_", param) 
    metrics_poly4 <- paste0("avg_", what, "_poly4_", param)
    metrics_poly6 <- paste0("avg_", what, "_poly6_", param)
    metrics_poly8 <- paste0("avg_", what, "_poly8_", param)
    
    plt <-
      ggplot(data, aes(x = n, linetype = Source)) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      geom_line(aes(y = get(metrics_lin), colour = "Linear Model"), lwd = 0.6, alpha = 0.8) +
      geom_line(aes(y = get(metrics_poly4), colour = "Polynomial (Deg. 4)"), lwd = 0.6, alpha = 0.8) +
      geom_line(aes(y = get(metrics_poly6), colour = "Polynomial (Deg. 6)"), lwd = 0.6, alpha = 0.8) +
      geom_line(aes(y = get(metrics_poly8), colour = "Polynomial (Deg. 8)"), lwd = 0.6, alpha = 0.8) +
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
        breaks = c("Linear Model", 
                   "Polynomial (Deg. 4)", "Polynomial (Deg. 6)", "Polynomial (Deg. 8)"),
        values = c("darkgreen", 
                   "orchid3", "violetred2", "maroon4")
      ) +
      #theme(legend.box = "vertical") + 
      theme_minimal() #+
    #guides(linetype = "Function")
    
    return(plt)
  }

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
                  top = text_grob("Performance Measurements",
                                  face = "bold", size = 22)
  )
figure

ggsave("./Paper/Graphics/6_Simstudy/PerformanceMeasurements_CompareApproaches/performance_sigma_mu.png", 
       plot = figure, width = 9, height = 11, units = "in", bg = "white")

