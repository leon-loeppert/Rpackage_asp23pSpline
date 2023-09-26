########################################################################################
# Visualize the different estimation approaches for function 3 and n = 500
# Plotting metrics value (y-axis) over different n (x- axis) (One plot per metric)----
########################################################################################

library(dplyr)
library(ggplot2)
library(ggpubr)
library(cowplot)
library(foreach)

## Load metrics
fits_data <- list.files("./Paper/SimulationStudy/FitsData_CompareApproach/result_2023-09-26_1719", 
                           pattern = "^fits_func", full.names = TRUE)
for (i in 1:length(fits_data)) {
  assign(
    tools::file_path_sans_ext(basename(fits_data))[i],
    readRDS(fits_data[i])
  )
}

# Get x-values
n <- nrow(get(tools::file_path_sans_ext(basename(fits_data))[1]))
x <- seq(0, 25, length.out = n)

# Get plot for DGP:
set.seed(5)
params <- asp23pSpline:::GenerateParameter()
data <- GenerateData(params = params, x = x)
source("./Paper/Graphics/PlotSplines_Paper.R")



colorvec <- c("palegreen2", "mediumpurple1", "darkmagenta", "orchid3", "purple2", "dodgerblue2", "red")
baseplot <- 
  PlotSplines(data, show_data = FALSE, show_DGP = TRUE, CI = T)
plotlist <- list()
i <- 1
lwd <- 0.8
for(approach in c(1, 2, 4, 6, 12, "B", "P")) {

  color <- colorvec[i]
  if (approach == "B") {
    title <- "B-Spline"
    mu <- unlist(fits_func5$avg_fit_mu_B)
    sigma <- unlist(fits_func5$avg_fit_sigma_B)
  } else if (approach == "P") {
    title <- "P-Spline"
    mu <- unlist(fits_func5$avg_fit_mu_P)
    sigma <- unlist(fits_func5$avg_fit_sigma_P)
  } else if (approach == 1) {
    title <- "Linear Model"
    mu <- unlist(fits_func5$avg_fit_mu_lin)
    sigma <- unlist(fits_func5$avg_fit_sigma_lin)
  } else {
    title <- paste0("Polynomial (deg. ", approach, ")")
    mu <- unlist(select(fits_func5, paste0("avg_fit_mu_poly", approach)))
    sigma <- unlist(select(fits_func5, paste0("avg_fit_sigma_poly", approach)))
  }
  
  # Calculate CI
  # crit <- qt(0.975, 500 - 2*approach - 2)
  crit <- 1.96
  CI_upper <- mu + crit * sigma
  CI_lower <- mu - crit * sigma
  
  data <-
    data.frame(x = x, mu = mu, sigma = sigma, CI_lower = CI_lower, CI_upper = CI_upper)
  plt <-
    baseplot +
      geom_line(aes(x = x, y = mu), data = data, linewidth = lwd, color = color) +
      geom_ribbon(data = data,
        aes(x = sort(x),
            y = mu,
            ymin = CI_lower,
            ymax = CI_upper
        ),
        fill = color,
        color = color,
        alpha = 0.1,
        outline.type = "both"
      ) +
      theme(plot.title = element_text(face = "bold", size = 22),
            axis.text = element_text(size = 14),
            axis.title = element_text(size = 14),
            legend.position = "none") +
      ggtitle(title)
  
  plt[["layers"]][[1]][["aes_params"]][["linewidth"]] <- lwd
  
  
  plotlist[[i]] <- 
    local({
      i <- i
      plt
    })
  i <- i + 1
}

empty_plot <-
  ggplot() + theme_void()


first <-
  ggarrange(plotlist = plotlist[1:(length(plotlist) - 1)],
            ncol = 2,
            nrow = 3)

second <-
  ggarrange(empty_plot, plotlist[[length(plotlist)]], empty_plot, ncol = 3, nrow = 1, widths = c(0.5, 1, 0.5))

plot_grid <-
  ggarrange(first, second, ncol = 1, nrow = 2, heights = c(3, 1))
  
plot_grid


ggsave(paste0("./Paper/Graphics/6_SimStudy/PerformanceMeasurements_CompareApproaches/CompareFitted_Approaches", n, ".png"), bg = "white", width = 14, height = 18, units = "in")

