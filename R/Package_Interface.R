##########################################################
##          Advanced Statistical Programming            ##
##                Topic: asp23pSpline                   ##
##                 - User interface -                   ##
##  by Laura Boehme, Heinke Thordsen and Leon Loeppert  ##
##########################################################


#################
# Initialization
#################

## Source functions: ----
source("./R/Create_Basis_Functions.R")
source("./R/Plot_Functions.R")
source("./R/Helper_Functions.R")
source("./R/Simulate_Data.R")
source("./R/Optimization_lambda.R")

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
PlotData(data) 

##################
# Basis functions
##################

# Creation of basis matrix: ----
Z <- CreateBasis(z, a, b, m, l)

# Visualization of basis functions: ----
PlotBasisCurves(z, Z, m, legend = FALSE, "normal")

# Creation of weighted basis matrix: ----
weighted_Z <- CreateWeightedBasis(Z, y)

# Visualization of weighted basis functions: ----
PlotBasisCurves(z, weighted_Z, m, legend = FALSE, "weighted")


#############
# B-splines
#############

# Prediction of B-spline mu: ----
f_hat <- spline_predict(weighted_Z)

# Visualization of B-splines: ----
plot_B <- PlotSpline(f_hat, penalized = FALSE)
plot_B


#############
# P-splines
#############

# Creation penalized weighted basis matrix: ----

optimal_lambda <- optimize_pspline(Z = Z, y = y)$lambda
PLS_Z <- CreatePenalizedBasis(Z, data$y, optimal_lambda) 
#@ Die PLS_Z wird in der Optimierung ja auch berechnet. Es ist also irgendwie unnötig, sie noch mal zu berechnen.
#@ Das sind so Sachen, da müssen wir bei der finalen Funtion auf jeden Fall noch mal ran und Doppelberechnungen vermeiden.


# Visualization of penalized weighted basis functions: ----
PlotBasisCurves(z, PLS_Z, m, legend = FALSE, "penalized")

# Prediction of P-spline mu: ----
f_hat <- spline_predict(PLS_Z)

# Visualization of  P-spline: -----
plot_P <- PlotSpline(f_hat, penalized = TRUE, optimal_lambda)
plot_P

# Comparison of B- and P-spline: -----
comparison_plot_B_P <- ggarrange(plot_B + ggtitle("B-Spline"), 
                                 plot_P + ggtitle(paste("P-Spline with",round(optimal_lambda,2),"as penalty parameter")), 
                                 ncol = 2, nrow = 1)
annotate_figure(comparison_plot_B_P, top = text_grob(paste("B- and P-Spline of Degree",l,"and",m,"knots"),
                                                     face = "bold", size = 14))

PlotSplineCompare(l, weighted_Z, PLS_Z, z, optimal_lambda, data)


###################
# Addding CI/scale
###################

# Estimation of scale (95% CI) via lmls package: ----
source("./R/LMLS Attempt.R")
source("./R/CI around splines.R")

plot_B_CI <- PlotSplineCI(l, m, weighted_Z, z, data, optimal_lambda, penalized = FALSE, CI)
plot_B_CI
plot_P_CI <- PlotSplineCI(l, m, PLS_Z, z, data, optimal_lambda, penalized = TRUE, CI)
plot_P_CI

ggarrange(plot_B_CI, plot_P_CI, ncol = 2, nrow = 1)

#############################


