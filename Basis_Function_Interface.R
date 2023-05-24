# Source CreateBasis() and PlotCurves() functions: ----
source("./Create_Basis_Functions.R")
source("./Plot_Basis_Functions.R")

# Initialization: ----
a <- 0 # left border; recommended to set min(z)
b <- 20 # right border; recommended to set max(z)
m <- 50 # number of knots 
degree <- 4 # degree of the Basis Functions
z <- seq(a, b, 0.01) # Data-vector (x-Axis): Can be replaced with actual data later

# Create basis matrix: ----
Z <- CreateBasis(z, a, b, m, degree)
View(Z)

# Visualization of basis matrix: ----
PlotBasisCurves(z, Z, legend = FALSE)


# LMLS Package Optimierung der beta Koeffizienten ist ähnlich wie Optimierung der Lambda Koeffizienten
# lambda schätzen nicht trivial bei GAMLSS
# Wie brignen wir das aktuelle Modell in ein location-scale model?

# degree 3, höher brauchts nicht; knoten so 20-40 sollten schon klappen

library(profvis)
profvis(CreateBasis(z, a, b, 20, degree))
