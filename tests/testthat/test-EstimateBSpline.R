###############################
# Testing
# B-Estimation Function
# Input for EstimateSplines()
###############################

test_that("EstimateBSpline() works", {
  #--------Data preprocessing--------------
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
  # Set parameters: ----
  a <- min(z) # left border; recommended to set min(z)
  b <- max(z) # right border; recommended to set max(z)
  m <- 30 # number of knots
  l <- 3 # degree of the Basis Functions
  n <- length(z)
  # Creation of basis matrix: ----
  Z <- CreateBasis(z, a, b, m, l, quantile_based = FALSE)
  #----------------------
  
  
  expect_error(
    EstimateBSpline(
      z,
      penalized = FALSE,
      knots = m,
      degree = l,
      init_method = "WLS",
      quantile_based = FALSE,
      trace = FALSE,
      outer_tol = 1e-5,
      maxit_outer = 200
    )
  )
  expect_error(
    EstimateBSpline(
      y,
      knots = m,
      degree = l,
      init_method = "WLS",
      quantile_based = FALSE,
      trace = FALSE,
      outer_tol = 1e-5,
      maxit_outer = 200,
      n = length(z)
    )
  )
  
  expect_s3_class(suppressWarnings(
    EstimateBSpline(
      z,
      y,
      knots = m,
      degree = l,
      quantile_based = FALSE,
      init_method = "WLS",
      outer_tol = 1e-5,
      maxit_outer = 200,
      trace = FALSE,
      n = length(z)
    )
  ), "SplineEstimation")
  
  expect_error(
    EstimateBSpline(
      z,
      y[1:300],
      knots = m,
      degree = l,
      init_method = "WLS",
      quantile_based = FALSE,
      trace = FALSE,
      outer_tol = 1e-5,
      maxit_outer = 200,
      n = n
    )
  )
  
})
