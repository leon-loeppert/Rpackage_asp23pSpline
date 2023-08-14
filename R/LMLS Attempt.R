library(lmls)

#hier ist klar zu machen, welches y und welches Z genutzt werden muss.

# Ab hier richtig: ----
regdata <- data.frame(y = data$y, Z)
formula <- as.formula(paste("~", paste(colnames(regdata)[-1], collapse = "+"), "-1"))
#rm(model)
model <- lmls(y ~ . -1, formula, data = regdata, reltol = 0.01)
summary(model)


mu <- predict(model, type = "response", predictor = "location")
mu
plot(data$x, mu, type = "l")
sigma <- predict(model, type = "response", predictor = "scale")
sigma

#CI_lower <- mu - 1.96*sigma
#CI_upper <- mu + 1.96*sigma

#ggplot(data)+
#  geom_point(aes(x=x, y=y)) +
#  geom_line(aes(x=x, y=mu), col = "red", lwd = 1.5) +
#  geom_ribbon(aes(x = x, y = y, ymin = CI_lower, ymax = CI_upper), alpha = 0.1, fill = "blue")
  
