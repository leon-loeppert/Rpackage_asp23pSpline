####################
# Testing
# Helper Functions
####################

test_that("CreateKnots() works", {
  random_number <- runif(n = 1, min = 1, max = 2000)
  set.seed(random_number)
  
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
  
  a <- min(z) # left border; recommended to set min(z)
  b <- max(z) # right border; recommended to set max(z)
  m <- 30 # number of knots
  l <- 3 # degree of the Basis Functions
  
  quantile_knots <-
    CreateKnots(a, b, m, quantile_based = TRUE, z = z)
  equaldistant_knots <-
    CreateKnots(a, b, m, quantile_based = FALSE, z = NULL)
  
  #number of knots
  expect_equal(length(quantile_knots), length(equaldistant_knots))
  
  #equal distance
  dist <- equaldistant_knots[2] - equaldistant_knots[1]
  for (i in (m):(2)) {
    
  }
  expect_equal(dist, equaldistant_knots[i] - equaldistant_knots[i - 1])
  
  #class
  expect_equal(class(equaldistant_knots), "numeric")
  expect_equal(class(quantile_knots), "numeric")
  
  ##INPUT
  
  #quantile_based is independent of a and b
  expect_equal(
    CreateKnots(
      a = a,
      m = m,
      quantile_based = TRUE,
      z = z
    ),
    expect_equal(
      CreateKnots(
        m = m,
        quantile_based = TRUE,
        z = z
      ),
      CreateKnots(
        a = a,
        b = b,
        m = m,
        quantile_based = TRUE,
        z = z
      )
    )
  )
  
  expect_equal(suppressWarnings({
    CreateKnots(
      a = b,
      b = a,
      m = m,
      quantile_based = FALSE,
      z = z
    )
  }),
  CreateKnots(
    a = a,
    b = b,
    m = m,
    quantile_based = FALSE,
    z = z
  ))
  
  expect_warning(
    CreateKnots(
      a = b,
      b = a,
      m = m,
      quantile_based = FALSE,
      z = z
    ),
    "The lower boundary \"a\" should be smaller than the upper boundary \"b\". Boundaries were swapped automatically."
  )
  
})

test_that("ind() works", {
  set.seed(2)
  
  n <- 500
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
  
  a <- min(z) # left border; recommended to set min(z)
  b <- max(z) # right border; recommended to set max(z)
  m <- 30 # number of knots
  l <- 3 # degree of the Basis Functions
  
  knots <- CreateKnots(a, b, m)
  j <- 3
  indicator <- indBasis(z, m, knots, j)
  
  expect_equal(length(indicator), n)
  
  ##INPUT
  expect_error(indBasis(z, m, c(1, 2, 3, 4, 5), j))
  
})

test_that("PenaltyMatrix() works", {
  k <- 9
  order <- 2
  penmat <- PenaltyMatrix(k = k, order = order)
  
  #ouput class
  expect_equal(is.matrix(penmat), TRUE)
  
  #output structure
  passed_number <- FALSE
  count <- 0
  for (i in 1:k) {
    if (penmat[1, i]) {
      count <- count + 1
      passed_number <- TRUE
    }
    if (passed_number == TRUE) {
      i <- k
    }
  }
  expect_equal(count, order + 1)
  
  ##DIFFERENT INPUT
  #error messages
  expect_error(PenaltyMatrix(k = -4, order = order))
  expect_error(PenaltyMatrix(k = 4, order = 0))
  expect_error(PenaltyMatrix(k = k, order = -3))
  
})
