##########################################################
##          Advanced Statistical Programming            ##
##                Topic: asp23pSpline                   ##
##                 - User interface -                   ##
##  by Laura Boehme, Heinke Thordsen and Leon Loeppert  ##
##########################################################

# Source Basis functions and PlotCurves functions: ----
source("./Create_Basis_Functions.R")
source("./Plot_Functions.R")

# Source HelperFunctions : ----
source("./Helper_Functions.R")

# Data simulation: ----
data <- simulate_data(222)
z <- data$x 

knots <- CreateKnots(a, b, m, equidistant = TRUE)
PlotData(data)

# Initialization: ----
a <- min(z) # left border; recommended to set min(z)
b <- max(z) # right border; recommended to set max(z)
m <- 30 # number of knots 
l <- 8 # degree of the Basis Functions

d <- m + l - 1

# Create basis matrix: ----
Z <- CreateBasis(z, a, b, m, l)
View(Z)

# Visualization of basis matrix: ----
PlotBasisCurves(z, Z, m, legend = FALSE, "normal")

#----------------------
# Create weighted basis matrix : ----
weighted_Z <- CreateWeightedBasis(l,d,z,knots,Z,data$y)

# Vizualization of weighted basis matrix: ----
PlotBasisCurves(z,weighted_Z, m, legend = FALSE, "weighted")

#----------------------
# Visualization of splines: ----
lambda <- 0
PlotSpline(l,m,weighted_Z,z,data, lambda, penalized = FALSE)

#----------------------
# Create weighted basis matrix : ----
lambda <- 20
PLS_Z <- CreatePenalizedBasis(Z, data$y,d, lambda)

# Vizualization of penalized basis matrix: ----
PlotBasisCurves(z, PLS_Z, m, legend = FALSE, "penalized")

# Visualization of penalized spline: -----
plot_weighted <- PlotSpline(l,m,weighted_Z ,z,data, lambda, penalized = F)
plot_penalized <- PlotSpline(l, m, PLS_Z, z, data, lambda, penalized = TRUE)
plot_penalized


ggarrange(plot_weighted,plot_penalized, ncol = 2, nrow = 1)


# Visualization of penalized and not-penalized spline: ----
PlotSplinePenalty(l, weighted_Z, PLS_Z, z, lambda,data)





