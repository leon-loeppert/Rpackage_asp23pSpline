## Source functions: ----
source("./R/Create_Basis_Functions.R")
source("./R/Plot_Functions.R")
source("./R/Helper_Functions.R")
source("./R/Simulate_Data.R")
source("./R/Optimization_Lambda.R")
library(lmls)

# Data simulation: ----
data <- SimulateData(6, 500)
z <- data$x 
y <- data$y

# Set parameters: ----
a <- min(z) # left border; recommended to set min(z)
b <- max(z) # right border; recommended to set max(z)
m <- 40 # number of knots 
l <- 3 # degree of the Basis Functions

# Plot data: ----
PlotData(z, y) 

##################
# Basis functions
##################

# Creation of basis matrix: ----
Z <- CreateBasis(z, a, b, m, l)



gamma <- solve(t(Z) %*% Z) %*% t(Z) %*% y

# Ab hier richtig: ----
regdata <- data.frame(y = data$y, Z)
formula <- as.formula(paste("~", paste(colnames(regdata)[-1], collapse = "+"), "-1"))
#rm(model)
model <- lmls(location = y ~ . -1, scale = formula, data = regdata)
summary(model)

gamma2 <- model$coefficients$location

gamma2 == gamma

weight_Z2 <- Z %*% diag(c(gamma2))
weighted_Z <- CreateWeightedBasis(Z, y)

attributes(weight_Z2) <- attributes(weighted_Z)
PlotBasisCurves(weighted_Z, legend = FALSE)
PlotBasisCurves(weight_Z2, legend = FALSE)



mu <- PredictSpline(weighted_Z)
mu2 <- PredictSpline(weight_Z2)
mu

plot(z, mu, type = "l")
plot(z, mu2, type = "l")

sigmafit <- predict(model, type = "response", predictor = "scale")
sigmafit2 <- exp(rowSums(Z%*% diag(c(model$coefficients$scale))))
