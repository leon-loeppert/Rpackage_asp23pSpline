  ##########################################################
  ##          Advanced Statistical Programming            ##
  ##                Topic: asp23pSpline                   ##
  ##                 - User interface -                   ##
  ##  by Laura Boehme, Heinke Thordsen and Leon Loeppert  ##
  ##########################################################
  
  
  ###################
  # Source functions
  ###################
  
  source("./R/Helper/Helper_Functions.R")
  source("./R/Data/Generate_Data.R")
  source("./R/BasisFunctions/Create_Basis_Functions.R")
  source("./R/Splines/Estimate_BSpline.R")
  source("./R/Helper/Helper_Functions_pOptimization.R")
  source("./R/Splines/Estimate_PSpline_Optimization.R")
  source("./R/Splines/EstimateSplines_Final_Function.R")
  source("./R/Plots/Plot_Functions.R")
  source("./R/Splines/Class_SplineEstimation.R")
  
  
  #######
  # Data 
  #######
  
  # Data simulation: ----
  data <- GenerateData(n = 500, randomness = TRUE, min = 0, max = 25, ordered = TRUE)
  z <- data$x 
  y <- data$y
  
  # Plot data: ----
  PlotSplines(data = data)
  
  
  ##################
  # Basis functions
  ##################
  
  # Set parameters: ----
  a <- min(z) # left border; recommended to set min(z)
  b <- max(z) # right border; recommended to set max(z)
  m <- 40 # number of knots 
  l <- 3 # degree of the Basis Functions
  
  # Creation of basis matrix: ----
  Z <- CreateBasis(z, a, b, m, l)
  
  # Visualization of basis functions: ----
  PlotBasisCurves(Z, legend = FALSE)
  
  
  #############
  # B-splines
  #############
  
  # Estimation of location, scale and its components: ----
  B_estimation <- EstimateSplines(z, y, spline_type = "B", m = m, l = l)
    # In case number of knots was to large and basis matrix was recalculated with lower m:
      # Z <- B_estimation$basis_matrix$Z
      # m <- B_estimation$basis_matrix$knots
  
  # Extraction of beta (basis matrix weights for location): ----
  betas <- B_estimation$weights$location
  
  # Extraction of weighted basis matrix for location: ----
  B_weighted_Z_loc <- B_estimation$weighted_basis$location
  
  # Visualization of weighted basis functions: ----
  PlotBasisCurves(B_weighted_Z_loc, legend = FALSE)
  
  # Extraction of prediction mu: ----
  B_mu_hat <- fitted(B_estimation)$location
  
  # Visualization of B-splines: ----
  B_plot <- PlotSplines(B_estimation = B_estimation,
                        CI = TRUE, level = 0.95, 
                        legend = TRUE)
  B_plot
  
  
  #############
  # P-splines
  #############
  
  # Estimation of location, scale and its components: ----
  P_estimation <-
    EstimateSplines(
      z, y, 
      m = m, l = l,
      spline_type = "P", # @ user has to specify these three arguments (mandatory!!)
      init_method = "lmls",
      estimation = B_estimation,
      lambda_criterion = "GAIC",
      trace = T
      ) # @ Zur Nachverfolgung aktivieren
  
  P_penweighted_Z_loc <- P_estimation$weighted_basis$location # Weighted Penalized Basis Matrix for mu
  P_mu_hat <- fitted(P_estimation)$location # P-Spline mu (predictions)
  P_sigma_hat <- fitted(P_estimation)$scale
  
  # Visualization of penalized weighted basis functions for mu: ----
  PlotBasisCurves(P_penweighted_Z_loc)
  
  # Visualization of P-spline: -----
  P_plot <- PlotSplines(P_estimation = P_estimation, 
                        CI = T, level = 0.95, 
                        legend = T)
  P_plot
  
  # Comparison of B- and P-spline: -----
  ggarrange(B_plot, 
            P_plot, 
            ncol = 2, nrow = 1)
  
  PlotSplines(B_estimation = B_estimation,
              P_estimation = P_estimation, 
              CI = TRUE, level = 0.95, legend = TRUE,
              show_B = TRUE, show_P = TRUE, # @ adjust as you wish :)
              show_DGP = TRUE, data = data, # @ You can now plot real data generating function; only works with data generated with GenerateData() function
              show_data = TRUE) 
  
