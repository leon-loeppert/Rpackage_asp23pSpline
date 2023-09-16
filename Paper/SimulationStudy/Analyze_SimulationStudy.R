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

#############################
#combine different plots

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

#############################
# analyse the metrices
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
# Compare different estimation approaches

set.seed(4)
data <- GenerateData(params = attributes(metrics_func7)$DGP_parameters, n = 500,
                     randomness = TRUE,
                     min = 0, max = 25)
PlotSplines(data)
#7
#----------------------lm----

summary(lm(y ~ x, data))

plotLM <- PlotSplines(data) +
  geom_smooth(aes(data$x,data$y),method='lm') + 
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
  geom_smooth(aes(data$x,data$y),method='lm',formula = y ~ poly(x,4)) + 
  labs(title = "Polynomial Model (4)")
ggsave("./Paper/Graphics/Comparison_Estimation/Estimation_PM4_plot.png", 
       plot = plotPM4, width = 3900, height = 3100, units = "px", bg = "white")

#----------------------polynomial estimation (8)----

summary(lm(y ~ x+x^2+x^3+x^4+x5+x^7+x^8, data))

plotPM8 <- PlotSplines(data) +
  geom_smooth(aes(data$x,data$y),method='lm',formula = y ~ poly(x,8)) + 
  labs(title = "Polynomial Model (8)")
ggsave("./Paper/Graphics/Comparison_Estimation/Estimation_PM8_plot.png", 
       plot = plotPM8, width = 3900, height = 3100, units = "px", bg = "white")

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

combi_plot <- ggarrange(plot_LM,plot_PM4,plotB, plotP,
         ncol = 2, nrow = 2)

