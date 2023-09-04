##########################################################
##          Advanced Statistical Programming            ##
##                Topic: asp23pSpline                   ##
##                 - User interface -                   ##
##         by Laura Boehme and Leon Loeppert            ##
##########################################################

################
# Load package
################

# devtools::install_git("https://gitlab.gwdg.de/team-datendrang/asp-splines", build_vignettes = TRUE)
library("asp23pSpline")

# Set seed:
set.seed(9)


#####################################
# Data generation and visualization 
#####################################

# Data simulation: ----
data <-
  GenerateData(
    n = 500,
    randomness = TRUE,
    min = 0,
    max = 25,
    ordered = TRUE
  )
z <- data$x 
y <- data$y

# Plot data: ----
PlotSplines(data = data)

# Estimation of location, scale and its components: ----
modelP <-
  EstimateSplines(
    z, y, 
    knots = m, degree = l,
    quantile_based = FALSE,
    spline_type = "P",
    init_method = "lmls",
    lambda_criterion = "GAIC",
    trace = TRUE
  ) 
PlotSplines(modelP)






###################
# Basis functions
###################

# Set parameters: ----
a <- min(z) # left border; recommended to set min(z)
b <- max(z) # right border; recommended to set max(z)
m <- 30 # number of knots 
l <- 3 # degree of the Basis Functions

# Creation of basis matrix: ----
Z <- CreateBasis(z, a, b, m, l,
                 quantile_based = FALSE)

# Visualization of basis functions: ----
PlotBasisCurves(Z, legend = FALSE)


#############
# B-splines
#############

# Estimation of location, scale and its components: ----
modelB <- EstimateSplines(z, y, 
                          knots = m, degree = l,
                          quantile_based = FALSE,
                          spline_type = "B"
                          )
 # In case number of knots was to large and basis matrix was recalculated with lower m:
   # Z <- modelB$basis_matrix$Z
   # m <- modelB$basis_matrix$knots$m
summary(modelB)

# Extraction of beta (basis matrix weights for location): ----
betas <- modelB$weights$location

# Extraction of weighted basis matrix for location: ----
B_weighted_Z_loc <- modelB$weighted_basis$location

# Visualization of weighted basis functions: ----
PlotBasisCurves(B_weighted_Z_loc, legend = FALSE)

# Extraction of prediction mu: ----
B_mu_hat <- fitted(modelB)$location

# Visualization of B-splines: ----
B_plot <- PlotSplines(model1 = modelB,
                     CI = TRUE, level = 0.95, 
                     legend = TRUE)
B_plot


#############
# P-splines
#############

# Estimation of location, scale and its components: ----
modelP <-
 EstimateSplines(
   z, y, 
   knots = m, degree = l,
   quantile_based = FALSE,
   spline_type = "P",
   init_method = "lmls",
   lambda_criterion = "GAIC",
   trace = TRUE
   ) 
summary(modelP)

P_penweighted_Z_loc <- modelP$weighted_basis$location # Weighted Penalized Basis Matrix for mu
P_mu_hat <- fitted(modelP)$location # P-Spline mu (predictions)
P_sigma_hat <- fitted(modelP)$scale

# Visualization of penalized weighted basis functions for mu: ----
PlotBasisCurves(P_penweighted_Z_loc)

# Visualization of P-spline: -----
plotP <- PlotSplines(model1 = modelP, 
                     CI = TRUE, level = 0.95, 
                     legend = T)
plotP

#####################################
# Visualization of B- and P-Splines
#####################################

# Comparison of B- and P-spline: -----
library(ggpubr)
ggarrange(B_plot, 
         P_plot, 
         ncol = 2, nrow = 1)

PlotSplines(model1 = modelB,
            model2 = modelP, 
            CI = TRUE, level = 0.95, legend = TRUE,
            show_B = TRUE, show_P = TRUE,
            show_DGP = TRUE, data = data,
            show_data = TRUE) 

