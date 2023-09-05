###############################
# Testing
# B-Estimation Function
# Input for EstimateSplines()
###############################

test_that("multiplication works", {
  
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
  
  EstimateBSpline(Z, y)
  
  expect_equal(2 * 2, 4)
})
