#####################################
# The Influence of Knots and Degree 
#####################################

library("asp23pSpline")
library(ggplot2)
library(ggpubr)
library(cowplot)
set.seed(9)

data <-
  GenerateData(
    n = 500,
    randomness = TRUE,
    min = 0,
    max = 25
  )

# Extract legend ----
modelB <- 
  EstimateSplines(
    data$x, data$y, 
    penalized = FALSE,
    knots = 10, degree = 3,
    trace = FALSE
  )

plt <- 
  PlotSplines(modelB, show_DGP = TRUE, legend = TRUE)[["plot_env"]][["plot"]] +
  theme(legend.position = "right",
        legend.text = element_text(size = 12)) +
  scale_color_manual(
    values = c("dodgerblue2", "red", "black"),
    breaks = c("B-Spline", "P-Spline", "Data generating process")
  ) +
  scale_linetype_manual(values = rep("dashed", 3),
                        breaks = c("B-Spline", "P-Spline", "Data generating process"),
                        label = c(rep("95% Confidence Interval", 2), "95% Tolerance Interval"))

plt[["plot_env"]][["CI_label"]] <- c(rep("95% Confidence Interval", 2), "95% Tolerance Interval")
plt[["plot_env"]][["spline_type"]] <- c("B-Spline", "P-Spline", "Data generating process")
plt[["layers"]][[1]][["aes_params"]][["alpha"]] <- 0.1
plt[["layers"]][[2]][["aes_params"]][["alpha"]] <- 0.6
plt[["layers"]][[2]][["aes_params"]]$linetype <- 5
plt[["layers"]][[2]][["aes_params"]]$linewidth <- 1
plt[["layers"]][[3]][["aes_params"]][["alpha"]] <- 0.05
plt[["layers"]][[4]][["aes_params"]]$linewidth <- 1
plt[["layers"]][[5]][["aes_params"]][["alpha"]] <- 0.1
plt[["layers"]][[2]][["mapping"]][["colour"]] <- "Data generating process"
plt

legend <- get_legend(plt)



# Influence of Knots ----

plotlist <- list()
i <- 1
for(m in c(3, 10, 30, 60)) {
  modelB <- 
    EstimateSplines(
      data$x, data$y, 
      penalized = FALSE,
      knots = m, degree = 3,
      trace = FALSE
    )
  plt <- PlotSplines(data, modelB, show_DGP = TRUE, CI = TRUE, legend = "paper")
  plt[["layers"]][[1]][["aes_params"]][["alpha"]] <- 0.1
  plt[["layers"]][[2]][["aes_params"]][["alpha"]] <- 0.6
  plt[["layers"]][[2]][["aes_params"]]$linetype <- 5
  plt[["layers"]][[2]][["aes_params"]]$linewidth <- 1
  plt[["layers"]][[3]][["aes_params"]][["alpha"]] <- 0.05
  plt[["layers"]][[4]][["aes_params"]]$linewidth <- 1
  plt[["layers"]][[5]][["aes_params"]][["alpha"]] <- 0.1
  plt$labels$title <- paste(m, "knots")
  
  plotlist[[i]] <- plt
  i <- i + 1
}
arranged_plots <- ggarrange(plotlist = plotlist)
ggarrange(arranged_plots, legend, ncol = 2, widths = c(1, 0.3))
ggsave("./Paper/Graphics/2_Theory/InfluenceOfKnots.png", bg = "white", width = 10, height = 6, units = "in")
#ggsave("./Paper/Graphics/2_Theory/InfluenceOfKnots.png", bg = "white", width = 10)


# Influence of Degree ----
plotlist <- list()
i <- 1
for(l in c(0, 1, 3, 10)) {
  modelB <- 
    EstimateSplines(
      data$x, data$y, 
      penalized = FALSE,
      knots = 10, degree = l,
      trace = FALSE
    )
  plt <- PlotSplines(data, modelB, show_DGP = TRUE, CI = TRUE, legend = "paper")
  plt[["layers"]][[1]][["aes_params"]][["alpha"]] <- 0.1
  plt[["layers"]][[2]][["aes_params"]][["alpha"]] <- 0.6
  plt[["layers"]][[2]][["aes_params"]]$linetype <- 5
  plt[["layers"]][[2]][["aes_params"]]$linewidth <- 1
  plt[["layers"]][[3]][["aes_params"]][["alpha"]] <- 0.05
  plt[["layers"]][[4]][["aes_params"]]$linewidth <- 1
  plt[["layers"]][[5]][["aes_params"]][["alpha"]] <- 0.1
  plt$labels$title <- paste("Degree", l)
  
  plotlist[[i]] <- plt
  i <- i + 1
}

arranged_plots <- ggarrange(plotlist = plotlist)
ggarrange(arranged_plots, legend, ncol = 2, widths = c(1, 0.3))
ggsave("./Paper/Graphics/2_Theory/InfluenceOfDegree.png", bg = "white", width = 10, height = 6, units = "in")
#ggsave("./Paper/Graphics/2_Theory/InfluenceOfDegree.png", bg = "white", width = 10)


# Invariance of P-Splines ----
modelP5_1 <-
  EstimateSplines(
    data$x, data$y, 
    penalized = TRUE,
    init_method = "PWLS",
    init_lambda_sigma = 0,
    knots = 5, degree = 2,
    trace = FALSE
  )
pltP_5_1 <- PlotSplines(modelP5_1, show_DGP = TRUE, CI = TRUE, legend = "paper")

modelP50_4 <-
  EstimateSplines(
    data$x, data$y, 
    penalized = TRUE,
    knots = 50, degree = 4,
    init_method = "PWLS",
    init_lambda_sigma = 0,
    trace = FALSE
  )
pltP_50_4 <- PlotSplines(modelP50_4, show_DGP = TRUE, CI = TRUE, legend = "paper")

modelP100_6 <-
  EstimateSplines(
    data$x, data$y, 
    penalized = TRUE,
    knots = 100, degree = 6,
    init_method = "PWLS",
    init_lambda_sigma = 0,
    trace = T
  )

pltP_100_6 <- PlotSplines(modelP100_6, show_DGP = TRUE, CI = TRUE, legend = "paper")
pltP_100_6

plots <- list(pltP_5_1, pltP_50_4, pltP_100_6)
titles <- 
  c("5 knots / Degree 2", "50 knots / Degree 4", "100 knots / Degree 6")
plotlist <- list()

for(i in 1:3) {
  plt <- 
    plots[[i]] 
  plt[["layers"]][[1]][["aes_params"]][["alpha"]] <- 0.1
  plt[["layers"]][[2]][["aes_params"]][["alpha"]] <- 0.6
  plt[["layers"]][[2]][["aes_params"]]$linetype <- 5
  plt[["layers"]][[2]][["aes_params"]]$linewidth <- 1
  plt[["layers"]][[3]][["aes_params"]][["alpha"]] <- 0.05
  plt[["layers"]][[4]][["aes_params"]]$linewidth <- 1
  plt[["layers"]][[5]][["aes_params"]][["alpha"]] <- 0.05
  
  plt$labels$title <- titles[i]
  
  plotlist[[i]] <- plt
}


arranged_plots <- ggarrange(plotlist = plotlist, ncol = 3)

# Get legend
plt <-
  pltP_5_1 + 
    theme(legend.position = "bottom",
          legend.text = element_text(size = 12)) +
    scale_color_manual(
      values = c("dodgerblue2", "red", "black"),
      breaks = c("B-Spline", "P-Spline", "Data generating process")
    ) +
    scale_linetype_manual(values = rep("dashed", 3),
                          breaks = c("B-Spline", "P-Spline", "Data generating process"),
                          label = c(rep("95% Confidence Interval", 2), "95% Tolerance Interval"))
  
plt[["plot_env"]][["CI_label"]] <- c(rep("95% Confidence Interval", 2), "95% Tolerance Interval")
plt[["plot_env"]][["spline_type"]] <- c("B-Spline", "P-Spline", "Data generating process")
plt[["layers"]][[1]][["aes_params"]][["alpha"]] <- 0.1
plt[["layers"]][[2]][["aes_params"]][["alpha"]] <- 0.6
plt[["layers"]][[2]][["aes_params"]]$linetype <- 5
plt[["layers"]][[2]][["aes_params"]]$linewidth <- 1
plt[["layers"]][[3]][["aes_params"]][["alpha"]] <- 0.05
plt[["layers"]][[4]][["aes_params"]]$linewidth <- 1
plt[["layers"]][[5]][["aes_params"]][["alpha"]] <- 0.05
plt[["layers"]][[2]][["mapping"]][["colour"]] <- "Data generating process"

legend <- get_legend(plt)
ggarrange(arranged_plots, legend, nrow = 2, heights = c(1, 0.3))

ggsave("./Paper/Graphics/2_Theory/PSplineInvarianceKnotsDegree.png", bg = "white", width = 11, height = 4, units = "in")

