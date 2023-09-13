#######################
# Plots for the Paper
#######################

#loading our package
library(asp23pSpline)
library(ggplot2)

set.seed(9)

#----Data simulation----
data <- GenerateData(
  n = 5000,
  randomness = TRUE,
  min = 0,
  max = 25
)
z <- data$x
y <- data$y

#----Initializing----
a <- min(z) # left border; recommended to set min(z)
b <- max(z) # right border; recommended to set max(z)
m <- 10 # number of knots


#----Creation of basis matrix and plots----
plot_list <- list()
for(d in 0:3) {
  Z <- CreateBasis(z, a, b, m, d, quantile_based = FALSE)
  plt <-
    PlotBasisCurves(Z, legend = "paper")
  plt$labels$title <- paste("Degree", d)
  
  plot_list[[d + 1]] <- plt
}

#----Basis function grid----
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

png("./Paper/Graphics/basis_functions.png", width = 600)
basis_grid
dev.off() # ggsave() funktioniert bei mir grad irgendwie nicht.

# ---- Weighted basis functions ----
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
# Extraction of weighted basis matrix for location: ----
B_weighted_Z_loc <- modelB$weighted_basis$location

plt_weighted_basis <-
  PlotBasisCurves(B_weighted_Z_loc, legend = "paper") +
  theme(plot.title = element_text(face="bold", size = 16))

# Adding data behind it:
plt_weighted_basis$layers <- 
  c(geom_point(data = data, aes(x = x, y = y), alpha = 0.4, inherit.aes = FALSE), 
    plt_weighted_basis$layers)
plt_weighted_basis

# Export ----
png("./Paper/Graphics/weighted_basis.png", width = 600)
plt_weighted_basis
dev.off()

# ---- B-Spline ----

plt_BP <- 
  PlotSplines(
    modelB,
    CI = FALSE,
    legend = "paper") +
  theme(plot.title = element_text(face="bold", size = 16))
plt_BP

# Export ----
png("./Paper/Graphics/b_spline.png", width = 600)
plt_BP
dev.off()
