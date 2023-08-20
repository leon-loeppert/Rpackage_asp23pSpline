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
source("./R/Helper_Functions.R")
source("./R/Generate_Data.R")
source("./R/Create_Basis_Functions.R")
source("./R/Estimate_BSpline.R")
source("./R/Estimate_PSpline.R")
source("./R/Plot_Functions.R")
source("./R/Optimization_Lambda.R")

# Data simulation: ----
data <- GenerateData(n = 500, randomness = TRUE)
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

#############
# B-splines
#############

# Estimation of location, scale and its components: ----
estimation_B <- EstimateBSpline(Z, y) 
View(estimation_B)

# Extraction of beta (basis matrix weights for location): ----
betas <- estimation_B$weights$location

# Extraction of weighted basis matrix for location: ----
weighted_Z_loc <- estimation_B$weighted_basis$location

# Visualization of weighted basis functions: ----
PlotBasisCurves(weighted_Z_loc, legend = FALSE)

# Extraction of prediction mu: ----
f_hat_B <- PredictSpline(estimation_B, type = "location")

# Visualization of B-splines: ----
plot_B <- PlotSpline(estimation_B, CI = TRUE, level = 0.95, legend = TRUE)
plot_B


#############
# P-splines
#############

# Optimization algorithm results
optimization_results <- Optimize_pSpline(Z = Z, y = y, method = "BFGS", criterion = "AIC")

optimal_lambda <- optimization_results$lambda
PLS_Z <- optimization_results$spline$PLS_Z # Weighted Penalized Basis Matrix for optimal lambda
f_hat_P <- optimization_results$spline$f_hat # P-Spline mu (predictions) for optimal lambda

# Visualization of penalized weighted basis functions: ----
PlotBasisCurves(PLS_Z)


# Visualization of  P-spline: -----
plot_P <- PlotSpline(f_hat_P, CI = FALSE, input_type = "prediction")
plot_P

# Comparison of B- and P-spline: -----
spline_comparison <- ggarrange(plot_B + ggtitle("B-Spline"), 
                                 plot_P + ggtitle(paste("P-Spline (penalty parameter:", round(optimal_lambda,2),")")), 
                                 ncol = 2, nrow = 1)
annotate_figure(spline_comparison, top = text_grob(paste("B- and P-Spline of degree", l, "and", m, "knots"),
                                                     face = "bold", size = 14))

PlotSplineCompare(z, y, f_hat_B, f_hat_P) 
# hier hast du z und y zu data geändert. Ist nicht ganz optimal, denn unser package sollte theoretisch auch generisch sein und nicht jeder Datensatz hat die gleiche Struktur wie unser Sample df...; 
# In allen anderen Plot functions in R würde man ja auch x und y immer einzeln definieren.

