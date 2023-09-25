#######################
# Plots for the Paper
#######################

#loading our package
library(asp23pSpline)
library(ggplot2)
library(ggpubr)

set.seed(9)

###### Set up ######

#---- Data simulation
data <- GenerateData(
  n = 5000,
  randomness = TRUE,
  min = 0,
  max = 25
)
z <- data$x
y <- data$y

#---- Initialization
a <- min(z) # left border; recommended to set min(z)
b <- max(z) # right border; recommended to set max(z)
m <- 10 # number of knots


###### Basis functions ######

#---- Creation of basis matrix and plots
plot_list <- list()
for(d in 0:3) {
  Z <- CreateBasis(z, a, b, m, d, quantile_based = FALSE)
  plt <-
    PlotBasisCurves(Z, legend = "paper") #+
   # theme(axis.text=element_text(size=12),
    #      axis.title=element_text(face = "bold", size=16))
    
  plt$labels$title <- paste("Degree", d)
  
  
  plot_list[[d + 1]] <- plt
}

#---- Basis function grid
  #title <- ggdraw() + 
  #  draw_label(
  #    paste("Basis functions with", m, "knots"),
  #    fontface = 'bold',
  #    size = 16
  #  ) 
basis_grid <- 
  plot_grid(
    plotlist = plot_list,
    labels = c("A", "B", "C", "D"),
    ncol = 2,
    nrow = 2
  )
#basis_grid <- 
#  plot_grid(
#    title, basis_grid,
#    ncol = 1, rel_heights = c(0.1, 1)
#  )
basis_grid

ggsave("./Paper/Graphics/5_Implementation/PlotBasisCurves.png", plot = basis_grid, width = 7, height = 5, units = "in", bg = "white")


###### Weighted (unpenalized) Basis functions ######

set.seed(22)
data <- GenerateData(
  n = 400,
  randomness = TRUE,
  min = 0,
  max = 25
)

modelB <- 
  EstimateSplines(
    data$x,
    data$y,
    penalized = FALSE,
    knots = 30,
    degree = 3,
    init_method = "WLS",
    quantile_based = FALSE,
    trace = FALSE
  )

# Extraction of weighted basis matrix for location
B_weighted_Z_loc <- modelB$weighted_basis$location

plt_weighted_basis <-
  PlotBasisCurves(B_weighted_Z_loc, data = data, legend = "paper") +
  theme(plot.title = element_text(face="bold", size = 16),
        axis.text=element_text(size=12),
        axis.title=element_text(size=16)) + 
  ggtitle("")

plt_weighted_basis

# Export
  # ggsave("./Paper/Graphics/5_Implementation/PlotWeightedBasisCurves.png", plot = plt_weighted_basis, width = 600, units = "px")


###### Penalized and Weighted Basis Curves ######

modelP <-
  EstimateSplines(
    data$x, data$y, 
    penalized = TRUE,
    knots = 30,
    degree = 3,
    quantile_based = FALSE,
    init_method = "PWLS",
    lambda_criterion = "GAIC",
    trace = TRUE,
    knot_reduction = TRUE
  ) 

P_penweighted_Z_loc <- modelP$weighted_basis$location # Weighted Penalized Basis Matrix for mu
P_mu_hat <- fitted(modelP, "location") # P-Spline mu (predictions)
P_sigma_hat <- fitted(modelP, "scale")

# Extraction of penalized and weighted basis matrix for location:
plt_pen_weighted_basis <-
  PlotBasisCurves(P_penweighted_Z_loc, data = data, legend = "paper") +
  theme(plot.title = element_text(face="bold", size = 16),
        axis.text=element_text(size=12),
        axis.title=element_text(size=16)) +
  ggtitle("")

plt_pen_weighted_basis

# Export
  #ggsave("./Paper/Graphics/5_Implementation/PlotPenalizedWeightedBasisCurves.png", 
  #       plot = plt_pen_weighted_basis, width = 7, height = 5, units = "in", bg = "white")
  #

# Create grid
penweighted_basis_grid <- 
  ggarrange(plt_weighted_basis, plt_pen_weighted_basis, ncol = 2, labels = c("A", "B"))

# Export
ggsave("./Paper/Graphics/5_Implementation/GridPlotPenWeightBasisCurves.png", 
       plot = penweighted_basis_grid, width = 10, height = 4, units = "in", bg = "white")

