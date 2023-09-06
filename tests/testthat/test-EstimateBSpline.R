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
  
  # Creation of basis matrix: ----
  Z <- CreateBasis(z, a, b, m, l, quantile_based = FALSE)
  #----------------------
  
  
  expect_error(EstimateBSpline(Z))
  expect_error(EstimateBSpline(y))
  expect_s3_class(suppressWarnings(EstimateBSpline(Z, y)), "SplineEstimation")
  
  expect_equal(class(Z), c("matrix", "array"))
  expect_error(EstimateBSpline(attributes(Z)$z))
  expect_error(EstimateBSpline(Z, y[1:300]))
  
})
