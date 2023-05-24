# Source CreateBasis(), CreateWeightedBasis()and PlotCurves() functions: ----
source("./Create_Basis_Functions.R")
source("./Create_Weighted_Basis_Functions.R")
source("./Plot_Basis_Functions.R")

# Source HelperFunctions : ----
source("./Helper_Functions.R")

# Data simulation: ----
data <- simulate_data(123)
z <- data$x #or z <- seq(a, b, 0.05)

# Initialization: ----
a <- min(z) # left border; recommended to set min(z)
b <- max(z) # right border; recommended to set max(z)
#@ Die Korrektur der Grenzen auf min und max funktioniert nur innerhalb der Create Funktion nicht aber außerhalb
m <- 20 # number of knots 
l <- 3 # degree of the Basis Functions
knots <- CreateKnots(a, b, m, equidistant = TRUE)

# Create basis matrix: ----
Z <- CreateBasis(z, a, b, m, l)
View(Z)

# Visualization of basis matrix: ----
PlotBasisCurves(z, Z, legend = FALSE)

# Create weighted basis matrix : ----

weighted_Z <- CreateWeightedBasis(degree,d,z,knots,Z,data$y)


# Vizualization of weighted basis matrix: ----
PlotBasisCurves(z,weighted_Z)

# Visualization of splines: ----
#@mit den einstellungen aus den Basisfunktionen optisch ansprechend machen
PlotSpline(weighted_Z,z)

#############################

# LMLS Package Optimierung der beta Koeffizienten ist ähnlich wie Optimierung der Lambda Koeffizienten
# lambda schätzen nicht trivial bei GAMLSS
# Wie brignen wir das aktuelle Modell in ein location-scale model?

