##########################################################
##          Advanced Statistical Programming            ##
##                Topic: asp23pSpline                   ##
##                 - User interface -                   ##
##  by Laura Boehme, Heinke Thordsen and Leon Loeppert  ##
##########################################################


################
# Initialization
################

## Source functions: ----
source("./R/Create_Basis_Functions.R")
source("./R/Plot_Functions.R")
source("./R/Helper_Functions.R")
source("./R/Simulate_Data.R")

# Data simulation: ----


par(mfrow = c(3, 3))

data <- SimulateData(1)
#PlotData(data)
z <- data$x 

# Set parameters: ----
a <- min(z) # left border; recommended to set min(z)
b <- max(z) # right border; recommended to set max(z)
m <- 15 # number of knots 
l <- 3 # degree of the Basis Functions
d <- m + l - 1

# Plot data: ----
knots <- CreateKnots(a, b, m, equidistant = TRUE)
PlotData(data)


##################
# Basis functions
##################

# Creation of basis matrix: ----
Z <- CreateBasis(z, a, b, m, l)
#Z

# Visualization of basis functions: ----
PlotBasisCurves(z, Z, m, legend = FALSE, "normal")

# Creation of weighted basis matrix: ----
weighted_Z <- CreateWeightedBasis(l, d, z, knots, Z, data$y)

# Visualization of weighted basis functions: ----
PlotBasisCurves(z, weighted_Z, m, legend = FALSE, "weighted")


#############
# B-splines
#############

# Visualization of B-splines: ----
plot_B <- PlotSpline(l, m, weighted_Z, z, data, lambda, penalized = FALSE)
plot_B


#############
# P-splines
#############

# Creation penalized weighted basis matrix: ----
lambda <- 10
PLS_Z <- CreatePenalizedBasis(Z, data$y, d, lambda)

# Visualization of penalized weighted basis functions: ----
PlotBasisCurves(z, PLS_Z, m, legend = FALSE, "penalized")

# Visualization of  P-spline: -----
plot_P <- PlotSpline(l, m, PLS_Z, z, data, lambda, penalized = TRUE)
plot_P

# Comparison of B- and P-spline: -----
ggarrange(plot_B, plot_P, ncol = 2, nrow = 1)
PlotSplineCompare(l, weighted_Z, PLS_Z, z, lambda,data)


###################
# Addding CI/scale
###################

# Estimation of scale (95% CI) via lmls package: ----
source("./R/LMLS Attempt.R")
source("./R/CI around splines.R")

plot_B_CI <- PlotSplineCI(l, m, weighted_Z, z, data, lambda, penalized = FALSE, CI)
plot_B_CI
plot_P_CI <- PlotSplineCI(l, m, PLS_Z, z, data, lambda, penalized = TRUE, CI)
plot_P_CI

ggarrange(plot_B_CI, plot_P_CI, ncol = 2, nrow = 1)

#############################


