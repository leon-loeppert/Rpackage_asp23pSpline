#############################
# Visualize the performance measurements:
# Plotting metrics value (y-axis) over different n (x- axis) (One plot per metric)----

# Load metrics
metrics_func1 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func1.rds")
metrics_func2 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func2.rds")
metrics_func3 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func3.rds")
metrics_func4 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func4.rds")
metrics_func5 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func5.rds")
metrics_func6 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func6.rds")
metrics_func7 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func7.rds")
metrics_func8 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func8.rds")
metrics_func9 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func9.rds")
metrics_func10 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func10.rds")


# Combine data for plotting
metrics_names <- ls(pattern = "^metrics_f")
combined_data <- do.call(rbind, lapply(metrics_names, get))
source_names <- rep(paste0("Func", 1:length(metrics_names)), each = nrow(get(metrics_names[1])))
combined_data$Source <- factor(source_names)

# nur bis n  = 500:
combined_data <-
  combined_data %>% 
  filter(n != 800)

#----------------------
# Bias for mu


# Create a ggplot
what <- "avg_mse_P_mu"
ggplot(combined_data, aes(x = n, y = get(what), color = factor(Source))) +
  geom_line() +
  geom_hline(yintercept = 0, linetype = "dashed") + 
  labs(
    x = "n",
    y = what
  )

ggplot(combined_data, aes(x = n, y = bias_P, color = factor(Source))) +
  geom_line() +
  geom_hline(yintercept = 0, linetype = "dashed") + 
  labs(
    title = "Bias_P vs. n",
    x = "n",
    y = "Bias_P"
  )

# Remove ugly functions:
#library(dplyr)
#combined_data <- combined_data %>% filter(Source != c("Func6", "Func7", "Func8"))

ggplot(combined_data, aes(x = n, y = bias_P, color = factor(Source))) +
  geom_line() +
  geom_hline(yintercept = 0, linetype = "dashed") + 
  labs(
    title = "Bias_P vs. n",
    x = "n",
    y = "Bias_P"
  )

# ----------------------

# Empirical standard deviation for mu

plot(metrics_func3$n, metrics_func3$esd_P, type = "line", col = "blue")
plot(metrics_func2$n, metrics_func2$esd_P, type = "line", col = "red")
plot(metrics_func4$n, metrics_func4$esd_P, type = "line", col = "yellow")
lines(metrics_func5$n, metrics_func5$esd_P, type = "line", col = "purple")
lines(metrics_func1$n, metrics_func1$esd_P, type = "line", col = "green")

ggplot(combined_data, aes(x = n, y = esd_P, color = factor(Source))) +
  geom_line() +
  geom_hline(yintercept = 1, linetype = "dashed") + 
  labs(
    title = "SD of P vs. n",
    x = "n",
    y = "SD P"
  )


# ----------------------

# Mean squared error for mu

plot(metrics_func2$n, metrics_func2$mse_P, type = "line", col = "red")
plot(metrics_func3$n, metrics_func3$mse_P, type = "line", col = "blue")
plot(metrics_func4$n, metrics_func4$mse_P, type = "line", col = "yellow")
plot(metrics_func5$n, metrics_func5$mse_P, type = "line", col = "purple")
plot(metrics_func1$n, metrics_func1$mse_P, type = "line", col = "green")
abline(h=0)

plot(metrics_func2$n, metrics_func2$mse_B, type = "line", col = "red")
plot(metrics_func3$n, metrics_func3$mse_B, type = "line", col = "blue")
plot(metrics_func4$n, metrics_func4$mse_B, type = "line", col = "yellow")
plot(metrics_func5$n, metrics_func5$mse_B, type = "line", col = "purple")
plot(metrics_func1$n, metrics_func1$mse_B, type = "line", col = "green")
abline(h=0)

ggplot(combined_data, aes(x = n, y = mse_B, color = factor(Source))) +
  geom_line() +
  geom_hline(yintercept = 0, linetype = "dashed") + 
  labs(
    title = "MSE_P vs. n",
    x = "n",
    y = "MSE_P"
  )

ggplot() +
  #geom_line(aes(x = n, y = mse_P), metrics_func1) +
  geom_line(aes(x = n, y = mse_P), metrics_func2) +
  geom_line(aes(x = n, y = mse_P), metrics_func3) +
  geom_line(aes(x = n, y = mse_P), metrics_func4) +
  geom_line(aes(x = n, y = mse_P), metrics_func5) 
  


#----------------------
#----------------------
# Compare P-Spline with B-Spline 

#MSE
plot(metrics_func1$n, metrics_func1$mse_B, type = "line", col = "blue")
lines(metrics_func1$n, metrics_func1$mse_P, col = "red")

#Bias
plot(metrics_func1$n, abs(metrics_func1$bias_B), type = "line", col = "blue")
lines(metrics_func1$n, abs(metrics_func1$bias_P), col = "red")

#ESD
plot(metrics_func1$n, metrics_func1$esd_B, type = "line", col = "blue")
lines(metrics_func1$n, metrics_func1$esd_P, col = "red")



