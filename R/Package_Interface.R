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
source("./R//Helper_Functions_pOptimization.R")
source("./R/Estimate_PSpline_Optimization.R")
source("./R/Plot_Functions.R")

# Data simulation: ----
data <- GenerateData(n = 1000, randomness = TRUE, min = 0, max = 25)
z <- data$x 
y <- data$y

# Set parameters: ----
a <- min(z) # left border; recommended to set min(z)
b <- max(z) # right border; recommended to set max(z)
m <- 40 # number of knots 
l <- 3 # degree of the Basis Functions

# Plot data: ----
PlotSplines(data = data)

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
B_estimation <- EstimateBSpline(Z, y) 

# Extraction of beta (basis matrix weights for location): ----
betas <- B_estimation$weights$location

# Extraction of weighted basis matrix for location: ----
B_weighted_Z_loc <- B_estimation$weighted_basis$location

# Visualization of weighted basis functions: ----
PlotBasisCurves(B_weighted_Z_loc, legend = FALSE)

# Extraction of prediction mu: ----
B_mu_hat <- PredictSpline(B_estimation, parameter = "location")

# Visualization of B-splines: ----
plot_B <- PlotSplines(B_estimation = B_estimation,
                      CI = TRUE, level = 0.95, 
                      legend = TRUE)
plot_B


#############
# P-splines
#############

# Estimation of location, scale and its components: ----
P_estimation <- outer_iteration(Z = Z, y = y, 
                                init_method = "lmls", 
                                outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-5, 
                                maxit_outer = 20, maxit_inner_mu = 20, maxit_inner_sigma = 100,
                                lambda_criterion = "GAIC",
                                max_lambda_mu = 100, max_lambda_sigma = 1e5, 
                                lambda_optim_step = 0.2,
                                trace = FALSE) # @ Zur Nachverfolgung aktivieren

P_penweighted_Z_loc <- P_estimation$weighted_basis$location # Weighted Penalized Basis Matrix for mu
P_mu_hat <- PredictSpline(P_estimation, parameter = "location") # P-Spline mu (predictions)
P_sigma_hat <- PredictSpline(P_estimation, parameter = "location")

# Visualization of penalized weighted basis functions for mu: ----
PlotBasisCurves(P_penweighted_Z_loc)

# Visualization of P-spline: -----
plot_P <- PlotSplines(P_estimation = P_estimation, 
                      CI = T, level = 0.95, 
                      legend = T)
plot_P

# Comparison of B- and P-spline: -----
ggarrange(plot_B, 
          plot_P, 
          ncol = 2, nrow = 1)

PlotSplines(B_estimation = B_estimation,
            P_estimation = P_estimation, 
            CI = TRUE, level = 0.95, legend = TRUE,
            show_B = TRUE, show_P = TRUE, # @ adjust as you wish :)
            show_DGP = TRUE, data = data,
            show_data = TRUE) # @ You can now plot real data generating function

