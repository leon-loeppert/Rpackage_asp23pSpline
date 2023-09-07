################################
# Plots for the Paper
################################

#loading our package
library(asp23pSpline)

set.seed(111232)

#----Data simulation----
data <- GenerateData(n = 500,randomness = TRUE,min = 0, max = 25)

#----Different data set----
#data("iris")
#data <- iris[,2:3]
#colnames(data) <- c("x","y")

z <- data$x 
y <- data$y
PlotSplines(data = data)

#----Initializing----
a <- min(z) # left border; recommended to set min(z)
b <- max(z) # right border; recommended to set max(z)
m <- 6 # number of knots 

#----Creation of basis matrix and plots----

#--degree 0
l <- 0
Z <- CreateBasis(z, a, b, m, l,quantile_based = TRUE)
plot_basis0 <- PlotBasisCurves(Z, legend = FALSE)
#--degree 1
l <- 1 
Z <- CreateBasis(z, a, b, m, l,quantile_based = TRUE)
plot_basis1 <- PlotBasisCurves(Z, legend = FALSE)
#--degree 2
l <- 2 
Z <- CreateBasis(z, a, b, m, l,quantile_based = TRUE)
plot_basis2 <- PlotBasisCurves(Z, legend = FALSE)
#--degree 3
l <- 3 
Z <- CreateBasis(z, a, b, m, l,quantile_based = TRUE)
plot_basis3 <- PlotBasisCurves(Z, legend = FALSE)

#----Visualization----


grid_plot <- plot_grid(plot_basis0, plot_basis1, 
          plot_basis2, plot_basis3, 
          labels=c("A", "B","C","D"), 
          ncol = 2, nrow = 2)
grid_plot

#----------------------

modelB <- EstimateSplines(z, y,
                          knots = 10, degree = 0,quantile_based = T,
                          spline_type = "B",
                          trace = T)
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

#----------------------



