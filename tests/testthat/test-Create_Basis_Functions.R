######################################################
# Testing
# Calculation of (weighted) basis function matrix
# and calculation of weighted basis matrix
######################################################

test_that("CreateBasis() works", {
  # Data simulation: ----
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
  
  a <- min(z)
  b <- max(z)
  m <- 30
  l <- 3
  
  ##DIFFERENT INPUT----
  #wrong boundaries
  expect_warning(
    CreateBasis(
      z,
      a = max(z),
      b = min(z),
      m = 30,
      l = 3,
      quantile_based = FALSE,
      original_run = TRUE,
      knots_vec = NULL
    )
  )
  #wrong degree
  expect_error(
    CreateBasis(
      z,
      a ,
      b ,
      m = 30,
      l = sample(1, -100:-1),
      quantile_based = FALSE,
      original_run = TRUE,
      knots_vec = NULL
    )
  )
  #too small knots
  expect_error(
    CreateBasis(
      z,
      a,
      b,
      m = sample(1, -100:1),
      l = sample(1, 0:5),
      quantile_based = FALSE,
      original_run = TRUE,
      knots_vec = NULL
    )
  )
  #narrow window
  expect_error(
    CreateBasis(
      z,
      a - runif(1, 1, 10),
      b + sample(1, 1, 10),
      m = sample(1, -100:1),
      l = sample(1, 0:5),
      quantile_based = FALSE,
      original_run = TRUE,
      knots_vec = NULL
    )
  )
  
  ##OUTPUT----
  #attributes
  m <-  sample(5:40, 1)
  l <- sample(1:6, 1)
  Z <- CreateBasis(
    z,
    a = min(z),
    b = max(z),
    m,
    l,
    quantile_based = FALSE,
    original_run = TRUE,
    knots_vec = NULL
  )
  
  expect_equal(
    names(attributes(Z)),
    c(
      "dim",
      "dimnames",
      "interval" ,
      "degree" ,
      "knots" ,
      "knots_vec",
      "knots_arrangement" ,
      "number_basis_functions",
      "z",
      "n" ,
      "transformations"
    )
  )
  
  expect_equal(attributes(Z)$transformations, "none")
  expect_equal(attributes(Z)$z, z)
  expect_equal(attributes(Z)$dim[1], dim(data)[1])
  expect_equal(attributes(Z)$dim[2], m + l - 1)
  expect_length(attributes(Z)$knots_vec,
                expect_equal(attributes(Z)$knots, m))
  
  
})


test_that("CreateWeightedBasis() works", {
  
  # Data simulation: ----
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
  
  a <- min(z)
  b <- max(z)
  m <- sample(5:40,1)
  l <- sample(1:5,1)
  
  z <- CreateBasis(z,a,b,m,l)
  
  #----------------------
  
  CreateWeightedBasis(Z, weights, parameter, penalized = FALSE)
  
})