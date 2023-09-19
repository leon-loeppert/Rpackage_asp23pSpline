data <- GenerateData(n = 500, 0, 25)
y <- data$y
x <- data$x

model_lin <- lmls(y ~ x + 1)
mu_lin <- fitted(model_lin, "location")
sigma_lin <- fitted(model_lin, "scale")

ggplot(data = data, aes(x = x, y = y)) +
  geom_point(alpha = 0.1) +
  geom_line(aes(y = mu_lin)) +
  geom_line(aes(y = mu_lin + 1.96*sigma_lin), linetype = "dashed") +
  geom_line(aes(y = mu_lin - 1.96*sigma_lin), linetype = "dashed")

model_poly3 <- lmls(y ~ poly(x, 10))
mu_poly3 <- fitted(model_poly3, "location")
sigma_poly3 <- fitted(model_poly3, "scale")

ggplot(data = data, aes(x = x, y = y)) +
  geom_point(alpha = 0.1) +
  geom_line(aes(y = mu_poly3)) +
  geom_line(aes(y = mu_poly3 + 1.96*sigma_poly3), linetype = "dashed") +
  geom_line(aes(y = mu_poly3 - 1.96*sigma_poly3), linetype = "dashed")

modelB <- EstimateSplines(x, y, FALSE)
PlotSplines(modelB)

modelP <- EstimateSplines(x, y, TRUE)
PlotSplines(modelP)
