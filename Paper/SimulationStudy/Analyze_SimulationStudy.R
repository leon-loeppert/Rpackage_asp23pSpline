#############################
# Visualize the performance measurements:
# Plotting metrics value (y-axis) over different n (x- axis) (One plot per metric)----

# Load metrics
metrics_func1 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func1.rds")
metrics_func2 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func2.rds")
metrics_func3 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func3.rds")
metrics_func4 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func4.rds")
metrics_func5 <- readRDS("./Paper/SimulationStudy/MetricsData/metrics_func5.rds")

# Combine data for plotting
combined_data <- rbind(metrics_func3, metrics_func4, metrics_func5)
combined_data$Source <- factor(rep(c("Func3", "Func4", "Func5"), each = nrow(metrics_func1)))

#----------------------
# Bias for mu


# Create a ggplot with log scale y-axis
ggplot(combined_data, aes(x = n, y = bias_B, color = factor(Source))) +
  geom_line() +
  geom_hline(yintercept = 0, linetype = "dashed") + 
  labs(
    title = "Bias_B vs. n",
    x = "n",
    y = "Bias_B"
  )

plot(metrics_func1$n, metrics_func1$bias_P, type = "line", col = "red")
lines(metrics_func2$n, metrics_func2$bias_P, type = "line", col = "blue")
lines(metrics_func3$n, metrics_func3$bias_P, type = "line", col = "orange")
lines(metrics_func4$n, metrics_func4$bias_P, type = "line", col = "purple")
lines(metrics_func5$n, metrics_func5$bias_P, type = "line", col = "green")
abline(h=0)

ggplot() +
 # geom_line(aes(x = n, y = bias_P), metrics_func1) +
  #geom_line(aes(x = n, y = bias_P), metrics_func2) +
  geom_line(aes(x = n, y = bias_P), metrics_func3) +
  geom_line(aes(x = n, y = bias_P), metrics_func4) +
  geom_line(aes(x = n, y = bias_P), metrics_func5) 


ggplot() +
  geom_line(aes(x = n, y = bias_B, color = "1"), metrics_func1) +
  geom_line(aes(x = n, y = bias_B, color = "2"), metrics_func2) +
  geom_line(aes(x = n, y = bias_B, color = "3"), metrics_func3) #+
  #geom_line(aes(x = n, y = bias_B, color = "4"), metrics_func4) +
  #geom_line(aes(x = n, y = bias_B, color = "5"), metrics_func5) 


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



