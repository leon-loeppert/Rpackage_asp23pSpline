############################################
## Simulation Study B- vs. P-Spline
## Performance Measurements - Tables
############################################

library(tidyverse)
library(kableExtra)
library(xtable)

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
combined_data <- do.call(rbind, lapply(metrics_names, get))
#source_names <- rep(paste0("Func", 1:5), each = nrow(get(metrics_names[1])))
source_names <- rep(1:length(metrics_names), each = nrow(get(metrics_names[1])))
combined_data$Source <- factor(source_names)

# Filter functions
selected_functions <- c(1, 5, 6, 9, 10)
combined_data <-
  combined_data %>% 
  filter(
    Source %in% selected_functions
  )
combined_data$Source <- factor(rep(seq_along(selected_functions), each = nrow(get(metrics_names[1]))))

#generate output tables for the latex file
# parameters: mu and sigma
# measures: bias, ese, mse
# n: 100,800,1500


latex_output_performance_measurements <- function(data = combined_data, interest, n_vec) {
  
  data <- combined_data
  # Select columns of interest
  if (interest == "P_mu") {
    metrics <- c("avg_bias_P_mu", "avg_ese_P_mu", "avg_mse_P_mu")
    data <-
      data %>%
      select(n, all_of(metrics), Source)
  } else if (interest == "B_mu") {
    metrics <- c("avg_bias_B_mu", "avg_ese_B_mu", "avg_mse_B_mu")
    data <-
      data %>%
      select(n, all_of(metrics), Source)
  } else if (interest == "P_sigma") {
    metrics <- c("avg_bias_P_sigma", "avg_ese_P_sigma", "avg_mse_P_sigma")
    data <-
      data %>%
      select(n, all_of(metrics), Source)
  } else if (interest == "B_sigma") {
    metrics <- c("avg_bias_B_sigma", "avg_ese_B_sigma", "avg_mse_B_sigma")
    data <-
      data %>%
      select(n, all_of(metrics), Source)
  }
  
  # Filter by n_vec
  data <- 
    data %>% 
    filter(n %in% n_vec)
  
  # Group table by function

  data <-
    data %>% 
    pivot_wider(
      names_from = n,
      values_from = all_of(metrics),
      names_sep = "_n"
    ) 
  
  # Round values:
  data <-
    data %>% 
    mutate_if(is.numeric,
              round,
              digits = 2
              )
  
  latex_text <- 
    kable(data, format = "latex", booktabs = T)

  return(latex_text)
}



interest_vec <- c("P_mu", "B_mu", "P_sigma", "B_sigma")
n_vec <- c(150, 500, 2000)

for(interest in interest_vec) {
  cat(latex_output_performance_measurements(data = combined_data, interest, n_vec), 
      file = paste0("./Paper/Tables/PerformanceMeasurements_BvsP/performance_measurements_", interest, ".txt"))
}
