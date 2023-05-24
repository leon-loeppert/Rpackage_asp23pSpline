# Source CreateBasis() and PlotCurves() functions: ----
source("./Create_Basis_Functions.R")
source("./Plot_Basis_Functions.R")

# Initialization: ----
a <- 0 # left border; recommended to set min(z)
b <- 20 # right border; recommended to set max(z)
m <- 20 # number of knots 
l <- 3 # degree of the Basis Functions
z <- seq(a, b, 0.01) # Data-vector (x-Axis): Can be replaced with actual data later

# Create basis matrix: ----
Z <- CreateBasis(z, a, b, m, l)
View(Z)

# Visualization of basis matrix: ----
PlotBasisCurves(z, Z, legend = FALSE)


# LMLS Package Optimierung der beta Koeffizienten ist ähnlich wie Optimierung der Lambda Koeffizienten
# lambda schätzen nicht trivial bei GAMLSS
# Wie brignen wir das aktuelle Modell in ein location-scale model?

