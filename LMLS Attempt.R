library(lmls)
f <- apply(weighted_Z, 1, sum)

summary(lmls(y ~ weighted_Z, ~ x, data))

mu <- summary(lmls(y ~ weighted_Z, ~x, data))$coef$location[1] + data$x * summary(lmls(y ~ x, ~x, data))$coef$location[2]

ggplot(data = data) +
  geom_line(aes(x = weighted_Z, y = mu))

# Example with a single predictor variable 'x'
model <- lmls(y ~ f, ~f, data = data)
summary(model)

model <- lmls(y~x, ~x, data)
summary(model)

mu <- predict(model, type = "response", predictor = "location")
mu

sigma <- predict(model, type = "response", predictor = "scale")
sigma

library(mgcv)

summary(gam(y ~ s(x, bs = "ps"), data= data))





# Idee!!

regdata <- data.frame(y = data$y, Z)

string_vector <- paste0("regdata$", colnames(regdata)[-1])
formula <- as.formula(paste(paste("~", paste(string_vector, collapse = " + ")), "-1"))
model <- lmls(y ~ . -1, formula, data = regdata)
model <- lmls(y ~ . -1, ~regdata$X2 + regdata$X3+regdata$X5+ regdata$X6+regdata$X7+
                +regdata$X8+regdata$X9+regdata$X10+regdata$X11+regdata$X12+regdata$X13+
                regdata$X14, data = regdata)

summary(model)


formula <- as.formula(paste("dependent_variable ~", paste(selected_vars, collapse = "+")))


# Ab hier richtig: ----
model <- lmls(y ~ . -1, ~X1+X2+X3+X4+X5+X6+X7+X8+X9+X10+X11+X12-1, data = regdata)
summary(model)


mu <- predict(model, type = "response", predictor = "location")
mu
sigma <- predict(model, type = "response", predictor = "scale")
sigma

CI_lower <- mu - 1.96*sigma
CI_upper <- mu + 1.96*sigma




ggplot(data)+
  geom_point(aes(x=x, y=y))+
  geom_line(aes(x=x, y=mu), col = "red", lwd = 1.5)+
  geom_ribbon(aes(x = x, y = y, ymin = CI_lower, ymax = CI_upper), alpha = 0.1, fill = "blue")
  
