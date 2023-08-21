library(lmls)

#hier ist klar zu machen, welches y und welches Z genutzt werden muss.
# hier muss generell noch mal genauer Fokus drauf gelegt werden.  

# Ab hier richtig: ----
regdata <- data.frame(y = data$y, Z)
formula <- as.formula(paste("~", paste(colnames(regdata)[-1], collapse = "+"), "-1"))
#rm(model)
model <- lmls(y ~ . -1, formula, data = regdata, reltol = 0.01)
summary(model)


mu22 <- predict(model, type = "response", predictor = "location")
mu
plot(data$x, mu, type = "l")
plot(data$x, mu2, type = "l")
plot(data$x, mu22, type = "l")

sigma <- predict(model, type = "response", predictor = "scale")
sigma
