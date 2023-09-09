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
  n = sample(100:600, 1)
  
  # Data simulation: ----
  data <-
    GenerateData(
      n = n,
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
  quantile_based <- ifelse(sample(0:1, 1) == 0, F, T)
  Z <- CreateBasis(z, a, b, m, l, quantile_based)
  
  
  #----------------------
  ##NOT PENALIZED
  ##B-Spline
  
  regdata <- data.frame(y = y, Z = Z)
  scale_formula <-
    as.formula(paste("~", paste(colnames(regdata)[-1], collapse = "+"), "-1"))
  
  modelB <-
    suppressWarnings(lmls(
      location = y ~ . - 1,
      scale = scale_formula,
      data = regdata
    ))
  
  # Calculate weighted basis matrices for location and scale
  weights <- modelB$coefficients
  params <- c("location", "scale")
  
  #----------------------
  
  ##OUTPUT
  #Location
  res <-
    CreateWeightedBasis(Z, weights = weights$location, params[1])
  expect_equal(class(res), c("matrix", "array"))
  expect_equal(attributes(res)$transformations, "weighted")
  expect_equal(attributes(res)$parameter, "location")
  expect_equal(attributes(res)$n, n)
  expect_equal(attributes(res)$degree, l)
  expect_equal(attributes(res)$knots, m)
  expect_equal(attributes(res)$z, z)
  expect_equal(attributes(res)$dim, c(n, m + l - 1))
  expect_equal(
    attributes(res)$knots_arrangement,
    ifelse(quantile_based, "quantile-based", "equidistant")
  )
  
  
  #Scale
  res <-
    CreateWeightedBasis(Z, weights = weights$scale, params[2], penalized = FALSE)
  expect_equal(class(res), c("matrix", "array"))
  expect_equal(attributes(res)$transformations, "weighted")
  expect_equal(attributes(res)$parameter, "scale")
  expect_equal(attributes(res)$n, n)
  expect_equal(attributes(res)$degree, l)
  expect_equal(attributes(res)$knots, m)
  expect_equal(attributes(res)$z, z)
  expect_equal(attributes(res)$dim, c(n, m + l - 1))
  expect_equal(
    attributes(res)$knots_arrangement,
    ifelse(quantile_based, "quantile-based", "equidistant")
  )
  
  #----------------------
  ##PENALIZED
  ##P-Spline
  #Location
  
  #random input for beta and gamma
  res <-
    CreateWeightedBasis(Z, weights$location, params[1], penalized = TRUE)
  expect_equal(class(res), c("matrix", "array"))
  expect_equal(attributes(res)$transformations, "weighted and penalized")
  expect_equal(attributes(res)$parameter, "location")
  expect_equal(attributes(res)$n, n)
  expect_equal(attributes(res)$degree, l)
  expect_equal(attributes(res)$knots, m)
  expect_equal(attributes(res)$z, z)
  expect_equal(attributes(res)$dim, c(n, m + l - 1))
  expect_equal(
    attributes(res)$knots_arrangement,
    ifelse(quantile_based, "quantile-based", "equidistant")
  )
  
  
  #Scale
  res <-
    CreateWeightedBasis(Z, weights$scale, params[2], penalized = TRUE)
  expect_equal(class(res), c("matrix", "array"))
  expect_equal(attributes(res)$transformations, "weighted and penalized")
  expect_equal(attributes(res)$parameter, "scale")
  expect_equal(attributes(res)$n, n)
  expect_equal(attributes(res)$degree, l)
  expect_equal(attributes(res)$knots, m)
  expect_equal(attributes(res)$z, z)
  expect_equal(attributes(res)$dim, c(n, m + l - 1))
  expect_equal(
    attributes(res)$knots_arrangement,
    ifelse(quantile_based, "quantile-based", "equidistant")
  )
  
})
