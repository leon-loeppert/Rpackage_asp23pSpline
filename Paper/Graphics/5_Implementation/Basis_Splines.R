#######################
# Plots for the Paper
#######################

#loading our package
library(asp23pSpline)
library(ggplot2)
library(ggpubr)

set.seed(9)

#####Setting the scenario########################
#----Data simulation
data <- GenerateData(
  n = 5000,
  randomness = TRUE,
  min = 0,
  max = 25
)
z <- data$x
y <- data$y

#----Initializing
a <- min(z) # left border; recommended to set min(z)
b <- max(z) # right border; recommended to set max(z)
m <- 10 # number of knots

#####Dataplots########################

#--------------------1
set.seed(23)
data <- GenerateData(
  n = 2000,
  randomness = TRUE,
  min = 0,
  max = 25
)
data1_plt <- PlotSplines(data, legend = "paper") +
  theme(plot.title = element_text(face="bold", size = 16),
        axis.text=element_text(size=12),
        axis.title=element_text(face = "bold", size=16))+
  labs(title = "")
#--------------------2
set.seed(123)
data <- GenerateData(
  n = 2000,
  randomness = TRUE,
  min = 0,
  max = 25
)
data2_plt <- PlotSplines(data, legend = "paper") +
  theme(plot.title = element_text(face="bold", size = 16),
        axis.text=element_text(size=12),
        axis.title=element_text(face = "bold", size=16))+
  labs(title = "")
#--------------------3
set.seed(462)
data <- GenerateData(
  n = 2000,
  randomness = TRUE,
  min = 0,
  max = 25
)
data3_plt <- PlotSplines(data, legend = "paper") +
  theme(plot.title = element_text(face="bold", size = 16),
        axis.text=element_text(size=12),
        axis.title=element_text(face = "bold", size=16))+
  labs(title = "")
#--------------------4
set.seed(9)
data <- GenerateData(
  n = 2000,
  randomness = TRUE,
  min = 0,
  max = 25
)
data4_plt <- PlotSplines(data, legend = "paper") +
  theme(plot.title = element_text(face="bold", size = 16),
        axis.text=element_text(size=12),
        axis.title=element_text(face = "bold", size=16))+
  labs(title = "")

#####Basis functions########################
#----Creation of basis matrix and plots
plot_list <- list()
for(d in 0:3) {
  Z <- CreateBasis(z, a, b, m, d, quantile_based = FALSE)
  plt <-
    PlotBasisCurves(Z, legend = "paper")
  plt$labels$title <- paste("Degree", d)
  
  plot_list[[d + 1]] <- plt
}

#----Basis function grid
title <- ggdraw() + 
  draw_label(
    paste("Basis functions with", m, "knots"),
    fontface = 'bold',
    size = 16
  ) 
basis_grid <- 
  plot_grid(
    plotlist = plot_list,
    labels = c("A", "B", "C", "D"),
    ncol = 2,
    nrow = 2
  )
basis_grid <- 
  plot_grid(
    title, basis_grid,
    ncol = 1, rel_heights = c(0.1, 1)
  )
basis_grid

ggsave("./Paper/Graphics/basis_functions.png", plot = basis_grid, width = 600, units = "px")

#####Weighted Basis functions########################
# ---- Weighted basis functions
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
    knots = m,
    degree = 3,
    init_method = "WLS",
    quantile_based = FALSE,
    trace = FALSE
  )
# Extraction of weighted basis matrix for location
B_weighted_Z_loc <- modelB$weighted_basis$location

plt_weighted_basis <-
  PlotBasisCurves(B_weighted_Z_loc, legend = "paper") +
  theme(plot.title = element_text(face="bold", size = 16),
        axis.text=element_text(size=12),
        axis.title=element_text(face = "bold", size=16))

# Adding data behind it:
plt_weighted_basis$layers <- 
  c(geom_point(data = data, aes(x = x, y = y), alpha = 0.4, inherit.aes = FALSE), 
    plt_weighted_basis$layers)
plt_weighted_basis

# Export
ggsave("./Paper/Graphics/weighted_basis.png", plot = plt_weighted_basis, width = 600, units = "px")

#####B-Spline########################
# ---- B-Spline 

plt_B <- 
  PlotSplines(
    modelB,
    CI = FALSE,
    legend = "paper") +
  theme(plot.title = element_text(face="bold", size = 16),
        axis.text=element_text(size=12),
        axis.title=element_text(face = "bold", size=16))
plt_B

# Export
ggsave("./Paper/Graphics/b_spline.png", plot = plt_B, width = 650,height = 400, units = "px")

#####Penalized and Weighted Basis function########################
# ---- P-Spline

modelP <-
  EstimateSplines(
    data$x, data$y, 
    penalized = TRUE,
    knots = m,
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
  PlotBasisCurves(P_penweighted_Z_loc, legend = "paper") +
  theme(plot.title = element_text(face="bold", size = 16),
        axis.text=element_text(size=12),
        axis.title=element_text(face = "bold", size=16))
plt_pen_weighted_basis

# Adding data behind it:
plt_pen_weighted_basis$layers <- 
  c(geom_point(data = data, aes(x = x, y = y), alpha = 0.4, inherit.aes = FALSE), 
    plt_pen_weighted_basis$layers)
plt_pen_weighted_basis

# Export
ggsave("./Paper/Graphics/penalized_weighted_basis.png", 
       plot = plt_pen_weighted_basis, width = 650, height = 400, bg = "white")

#####P-Spline########################
# ---- P-Spline
plt_P <-
  PlotSplines(
    modelP,
    CI = F,
    legend = "paper") +
  theme(plot.title = element_text(face="bold", size = 16),
        axis.text=element_text(size=12),
        axis.title=element_text(face = "bold", size=16))
plt_P
# Export
ggsave("./Paper/Graphics/p_spline.png", plot = plt_P, 
       width = 600, height = 400, units = "px")

#####Comparison########################

plot_B_P <- ggarrange(plt_B,
          plt_P,
          ncol = 2, nrow = 1
)
plot_B_P
# Export
ggsave("./Paper/Graphics/comparison_b_p_spline.png", 
       plot = plot_B_P, width = 600, height = 400, units = "px",
       bg = "weight")


comp_B_P <- PlotSplines(
  modelB,
  modelP,
  CI = T,
  level = 0.95,
  legend = "paper",
  show_DGP = F,
  show_fit = TRUE,
  show_data = TRUE
) +
  theme(plot.title = element_text(face="bold", size = 16),
        axis.text=element_text(size=12),
        axis.title=element_text(face = "bold", size=16))
comp_B_P
# Export
ggsave("./Paper/Graphics/comparison2_b_p_spline.png", 
       plot = comp_B_P, width = 600, height = 400, bg = "white", units = "px")

comp_B_P_DGP <- PlotSplines(
  modelB,
  modelP,
  CI = F,
  level = 0.95,
  legend = "paper",
  show_DGP = TRUE,
  show_fit = TRUE,
  show_data = TRUE
) +
  theme(plot.title = element_text(face="bold", size = 16),
        axis.text=element_text(size=12),
        axis.title=element_text(face = "bold", size=16))
comp_B_P_DGP
# Export
ggsave("./Paper/Graphics/comparison_b_p_dgp_spline.png", 
       plot = comp_B_P_DGP, width = 600, height = 400, bg = "white", units = "px")
