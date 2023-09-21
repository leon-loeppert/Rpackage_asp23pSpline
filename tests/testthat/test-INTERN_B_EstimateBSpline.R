###############################
# Testing
# B-Estimation Function
# Input for EstimateSplines()
###############################
set.seed(20)
test_that("EstimateBSpline() works", {
  #--------Data preprocessing--------------
  data <-
    GenerateData(
      n = 500,
      randomness = TRUE,
      min = 0,
      max = 25,
      sorted = TRUE
    )
  x <- data$x
  y <- data$y
  # Set parameters: ----
  a <- min(x) # left border; recommended to set min(z)
  b <- max(x) # right border; recommended to set max(z)
  m <- 25 # number of knots
  l <- 3 # degree of the Basis Functions
  n <- length(x)
  # Creation of basis matrix: ----
  Z <- CreateBasis(z = x, a, b, m, l, quantile_based = FALSE)
  #----------------------
  
  
  expect_s3_class(suppressWarnings(
    EstimateBSpline(
      x,
      y,
      knots = m,
      degree = l,
      quantile_based = FALSE,
      init_method = "WLS",
      outer_tol = 1e-5,
      maxit_outer = 100,
      trace = FALSE,
      knot_reduction = TRUE,
      n = n
    )
  ), "SplineEstimation")
})
