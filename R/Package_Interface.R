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
source("./R/Optimization_Lambda.R")

# Data simulation: ----
data <- SimulateData(3, 500)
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

# Visualization of basis functions: ----
PlotBasisCurves(Z, legend = FALSE)

# Creation of weighted basis matrix: ----
weighted_Z <- CreateWeightedBasis(Z, y)


# Visualization of weighted basis functions: ----
PlotBasisCurves(weighted_Z, legend = FALSE)


#############
# B-splines
#############

# Prediction of B-spline mu: ----
f_hat_B <- PredictSpline(weighted_Z)

# Visualization of B-splines: ----
plot_B <- PlotSpline(f_hat_B)
plot_B


#############
# P-splines
#############

# Optimization algorithm results
optimization_results <- Optimize_pSpline(Z = Z, y = y, method = "asp23pSpline", criterion = "AIC")


optimal_lambda <- optimization_results$lambda
PLS_Z <- optimization_results$spline$PLS_Z # Weighted Penalized Basis Matrix for optimal lambda
f_hat_P <- optimization_results$spline$f_hat # P-Spline mu (predictions) for optimal lambda

# Visualization of penalized weighted basis functions: ----
PlotBasisCurves(PLS_Z)


# Visualization of  P-spline: -----
plot_P <- PlotSpline(f_hat_P)
plot_P

# Comparison of B- and P-spline: -----
spline_comparison <- ggarrange(plot_B + ggtitle("B-Spline"), 
                                 plot_P + ggtitle(paste("P-Spline (penalty parameter:", round(optimal_lambda,2),")")), 
                                 ncol = 2, nrow = 1)
annotate_figure(spline_comparison, top = text_grob(paste("B- and P-Spline of degree", l, "and", m, "knots"),
                                                     face = "bold", size = 14))

PlotSplineCompare(z, y, f_hat_B, f_hat_P)


###################
# Addding CI/scale
###################

# Estimation of scale (95% CI) via lmls package: ----
source("./R/LMLS_attempt.R") #@ hier muss ich Dinge noch ein wenig klarer machen
source("./R/CI_plot.R")

  # sigma kommt von source("./R/LMLS Attempt.R")
plot_B_CI <- PlotSplineCI(z, y, f_hat_B, sigma)
plot_B_CI
plot_P_CI <- PlotSplineCI(z, y, f_hat_P, sigma)
plot_P_CI

CI_comparison <- ggarrange(plot_B_CI, plot_P_CI, ncol = 2, nrow = 1)
annotate_figure(CI_comparison, top = text_grob(paste("B- and P-Spline of degree", l, "and", m, "knots"),
                                                     face = "bold", size = 14))


