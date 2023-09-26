############################################
## Simulation Study B- vs. P-Spline
## Performance Measurements - Tables
############################################

library(tidyverse)
library(kableExtra)
library(xtable)

## Load metrics
metrics_data <- list.files("./Paper/SimulationStudy/MetricsDataCompareApproach/result_2023-09-26_1501", 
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
source_names <- rep(1:length(metrics_names), each = nrow(get(metrics_names[1])))
combined_data$Source <- factor(source_names)

# Filter n and select third function
combined_data <- 
  combined_data %>% 
  filter(n %in% c(150, 500, 2000)) %>% 
  filter(Source == 3) # 3. Funktion; entspricht der 5. bei den 10 Funktionen

# Get data for B- and P-Splines, filter n = 150, 500, 2000
dataBP <- 
  readRDS("./Paper/SimulationStudy/MetricsData/result_2023-09-25_0815/metrics_func5.rds") # 3. Funktion ist 5. im Run mit allen 10
dataBP <-
  dataBP %>% 
  filter(n %in% c(150, 500, 2000)) %>% 
  select(-n)

# Combine data
combined_data <-
  cbind(dataBP, combined_data)

combined_data <-
  combined_data %>% 
  mutate_if(is.numeric,
            round,
            digits = 2
  )

# Table for mu:
combined_data_mu <-
  combined_data[, grep("mu", colnames(combined_data))]
a <- 1
mu_matrix <- matrix(NA, ncol = 9, nrow = 7)
for(f in seq(1, 21, by = 3)) {
  i <- 1
  for (j in f:(f + 2)) {
    for (k in (1:3)) {
      mu_matrix[a, i] <- combined_data_mu[k, j]
      i <- i + 1
    }
  }
  a <- a + 1
}

# Table for sigma:
combined_data_sigma <-
  combined_data[, grep("sigma", colnames(combined_data))]
a <- 1
sigma_matrix <- matrix(NA, ncol = 9, nrow = 7)
for(f in seq(1, 21, by = 3)) {
  i <- 1
  for (j in f:(f + 2)) {
    for (k in (1:3)) {
      sigma_matrix[a, i] <- combined_data_sigma[k, j]
      i <- i + 1
    }
  }
  a <- a + 1
}

# Round values
mu_matrix <- round(mu_matrix, 2)
sigma_matrix <- round(sigma_matrix, 2)

# Convert to dataframe and add column with approach
approach <- c("B-Spline", "P-Spline", "Linear", "Poly (2)", "Poly (4)", "Poly (6)", "Poly (12)")
mu_data <- as.data.frame(mu_matrix)
mu_data <- cbind(approach, mu_data)

sigma_data <- as.data.frame(sigma_matrix)
sigma_data <- cbind(approach, sigma_data)

# Export as Latex Table
latex_text_mu <- 
  kable(mu_data, format = "latex", booktabs = T)

latex_text_sigma <- 
  kable(sigma_data, format = "latex", booktabs = T)

cat(latex_text_mu, 
    file = paste0("./Paper/Tables/PerformanceMeasurements_CompareApproaches/performance_measurements_approaches_mu.txt"))

cat(latex_text_sigma, 
    file = paste0("./Paper/Tables/PerformanceMeasurements_CompareApproaches/performance_measurements_approaches_sigma.txt"))

