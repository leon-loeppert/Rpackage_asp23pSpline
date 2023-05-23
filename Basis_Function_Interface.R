# Source CreateBasis() and PlotCurves() functions: ----
source("./Create_Basis_Functions.R")
source("./Plot_Basis_Functions.R")

# Initialization: ----
a <- 0 # left border; recommended to set min(z)
b <- 4 # right border; recommended to set max(z)
m <- 5 # number of knots 
degree <- 3 # degree of the Basis Functions
z <- seq(a, b, 0.01) # Data-vector (x-Axis): Can be replaced with actual data later

# Create basis matrix: ----
B <- CreateBasis(z, a, b, m, degree)
View(B)

# Visualization of basis matrix: ----
PlotBasisCurves(z, B)
