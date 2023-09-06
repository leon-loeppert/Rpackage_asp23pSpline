###############################
# Testing
# P-Spline Optimization
# Outer iteration
# Input for EstimatePSpline()
###############################

test_that("Outer() works", {
  #--------Data preprocessing--------------
  n <- sample(100:600, 1)
  data <-
    GenerateData(
      n ,
      randomness = TRUE,
      min = 0,
      max = 25,
      ordered = TRUE
    )
  z <- data$x
  y <- data$y
  # Set parameters: ----
  a <- min(z) # left border; recommended to set min(z)
  b <- max(z) # right border; recommended to set max(z)
  m <- sample(5:40, 1) # number of knots
  l <- sample(1:5, 1) # degree of the Basis Functions
  
  
  #----------------------
  lower = min(z) # Lower bound of basis functions
  upper = max(z) # Upper bound of basis functions
  init_method <-
    c("lmls", "ols", "sample_statistics", "estimation_result")
  # Controls that do not have to be changed and are working well on default:
  outer_tol = 1e-5
  mu_tol = 1e-5
  sigma_tol = 1e-5
  maxit_outer = 30
  maxit_inner_mu = 80
  maxit_inner_sigma = 80
  lambda_criterion = "GAIC"
  init_lambda_mu = 0
  init_lambda_sigma = 0
  trace = F
  
  # Creation of basis matrix: ----
  Z <- CreateBasis(z, a, b, m, l, quantile_based = FALSE)
  
  #----------------------
  
  #res <- outer_iteration(Z,
  #                y,
  #                init_method[1],
  #                outer_tol,
  #                mu_tol,
  #                sigma_tol,
  #                maxit_outer,
  #                maxit_inner_mu,
  #                maxit_inner_sigma,
  #                lambda_criterion,
  #                init_lambda_mu,
  #                init_lambda_sigma,
  #                trace)
  #
  #expect_s4_class(res,"list")
})
