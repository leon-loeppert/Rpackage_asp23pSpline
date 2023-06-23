# Source Basis functions and PlotCurves functions: ----
source("./Create_Basis_Functions.R")
source("./Plot_Functions.R")

# Source HelperFunctions : ----
source("./Helper_Functions.R")

# Data simulation: ----
data <- simulate_data(222)
z <- data$x #or 
#z <- seq(a, 2, 0.05)
#@ maybe visualize the data beforehand
#@ different simulation data --> simulation study
knots <- CreateKnots(a, b, m, equidistant = TRUE)
PlotData(data)

# Initialization: ----
a <- min(z) # left border; recommended to set min(z)
b <- max(z) # right border; recommended to set max(z)
#@ Die Korrektur der Grenzen auf min und max funktioniert nur innerhalb der Create Funktion nicht aber außerhalb
#@ Was meinst du damit?
#@ in CreateBasis hast du den Fall abgefangen, wenn a > min(z), dann hast du in der CreateBasis a = min(z) gesetzt (gleiches für b) außerhalb von CreateBasis ist a> min(z) aber immernoch
m <- 10 # number of knots 
l <- 3 # degree of the Basis Functions
knots <- CreateKnots(a, b, m, equidistant = TRUE)

# Create basis matrix: ----
Z <- CreateBasis(z, a, b, m, l)
View(Z)

# Visualization of basis matrix: ----
PlotBasisCurves(z, Z, legend = FALSE)

# Create weighted basis matrix : ----
weighted_Z <- CreateWeightedBasis(l,d,z,knots,Z,data$y)

# Vizualization of weighted basis matrix: ----
PlotBasisCurves(z,weighted_Z, legend = FALSE, weighted_plot = TRUE)

# Visualization of splines: ----
PlotSpline(l,weighted_Z,z,data)

#############################

# LMLS Package Optimierung der beta Koeffizienten ist ähnlich wie Optimierung der Lambda Koeffizienten
# lambda schätzen nicht trivial bei GAMLSS
# SImulationstudie: --> Daten die beser zum Vergleich sind.
# Wie brignen wir das aktuelle Modell in ein location-scale model?

#Ols für den ersten guess um das dann zu fitten
#xß --> mu und sigma (abwechselnd schätzen)


