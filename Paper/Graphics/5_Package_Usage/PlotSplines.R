library(ggplot2)
library(ggpubr)

###### Generate Data ###### 
set.seed(22)
data <- GenerateData(
  n = 400,
  randomness = TRUE,
  min = 0,
  max = 25
)


###### B-Spline ######
modelB <-
  EstimateSplines(
    data$x,
    data$y,
    penalized = FALSE,
    knots = 30,
    degree = 3,
    init_method = "WLS",
    quantile_based = FALSE,
    trace = FALSE
  )

plt_B <-
  PlotSplines(modelB,
              CI = FALSE,
              legend = "paper") +
  theme(plot.title = element_text(face = "bold", size = 16),
        axis.text = element_text(size = 14),
        axis.title = element_text(size = 14))

plt_B


###### P-Spline ######
modelP <-
  EstimateSplines(
    data$x, data$y, 
    penalized = TRUE,
    knots = 30,
    degree = 3,
    quantile_based = FALSE,
    init_method = "PWLS",
    lambda_criterion = "GAIC",
    trace = TRUE
  ) 

plt_P <-
  PlotSplines(modelP,
              CI = F,
              legend = "paper") +
  theme(plot.title = element_text(face = "bold", size = 16),
        axis.text = element_text(size = 14),
        axis.title = element_text(size = 14))

plt_P


# Create grid
plot_B_P <- 
  ggarrange(
    plt_B,
    plt_P,
    ncol = 2, 
    nrow = 1,
    labels = c("A", "B")
    )
plot_B_P

# Export
ggsave(
  "./Paper/Graphics/5_Implementation/PlotSplines_B_P_comparison.png",
  plot = plot_B_P,
  width = 10,
  height = 4,
  units = "in",
  bg = "white"
)



##### Comparison plots (including CI) ##### 

# B-Spline vs. P-Spline
plot_BvsP <- PlotSplines(
  modelB,
  modelP,
  CI = TRUE,
  level = 0.95,
  legend = "paper",
  show_DGP = FALSE,
  show_fit = TRUE,
  show_data = TRUE
) +
  theme(
    plot.title = element_text(face = "bold", size = 15),
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 14)
  ) +
  ggtitle("B-Spline vs. P-Spline")

plot_BvsP 


# B-Spline vs. DGP

plot_BvsDGP <- PlotSplines(
  modelB,
  CI = TRUE,
  level = 0.95,
  legend = "paper",
  show_DGP = TRUE,
  show_fit = TRUE,
  show_data = TRUE
)  +
  theme(
    plot.title = element_text(face = "bold", size = 15),
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 14)
  ) +
  ggtitle("B-Spline vs. DGP")

plot_BvsDGP


# B-Spline vs. DGP

plot_PvsDGP <- PlotSplines(
  modelP,
  CI = TRUE,
  level = 0.95,
  legend = "paper",
  show_DGP = TRUE,
  show_fit = TRUE,
  show_data = TRUE
)  +
  theme(
    plot.title = element_text(face = "bold", size = 15),
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 14)
  ) +
  ggtitle("B-Spline vs. DGP")

plot_PvsDGP

# Get common legend
legend_plot <-
  PlotSplines(
    modelB,
    modelP,
    legend = "paper",
    show_DGP = TRUE, 
    CI = TRUE
  ) + theme(legend.position = "bottom",
            legend.box="vertical",
        legend.text = element_text(size = 12)) +
  scale_color_manual(
    values = c("dodgerblue2", "red", "black"),
    breaks = c("B-Spline", "P-Spline", "Data generating process")
  ) +
  scale_linetype_manual(values = rep("dashed", 3),
                        breaks = c("B-Spline", "P-Spline", "Data generating process"),
                        label = c(rep("95% Confidence Interval", 2), "95% Tolerance Interval"))

legend_plot[["plot_env"]][["CI_label"]] <- c(rep("95% Confidence Interval", 2), "95% Tolerance Interval")
legend_plot[["plot_env"]][["spline_type"]] <- c("B-Spline", "P-Spline", "Data generating process")
legend_plot[["layers"]][[2]][["mapping"]][["colour"]] <- "Data generating process"

legend <-
  get_legend(legend_plot)


# Plot grid + legend
firstrow <-
  ggarrange(
    plot_BvsDGP,
    plot_PvsDGP,
    ncol = 2, 
    nrow = 1,
    labels = c("A", "B")
  )

secondrow <-
  ggarrange(
    NULL,
    plot_BvsP,
    NULL,
    ncol = 3,
    nrow = 1,
    widths = c(0.5, 1, 0.5),
    labels = c("", "C", "")
  )

comparison_plots <-
  ggarrange(
    firstrow,
    secondrow,
    nrow = 2, 
    ncol = 1
  )

comparison_plots <-
  ggarrange(
    comparison_plots,
    legend,
    nrow = 2,
    ncol = 1,
    heights = 
      c(0.91, 0.09)
  )

comparison_plots

# Export
ggsave(
  "./Paper/Graphics/5_Implementation/PlotSplines_B_P_comparison_CI_DGP.png",
  plot = comparison_plots,
  width = 10,
  height = 9,
  units = "in",
  bg = "white"
)


