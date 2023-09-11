########################
# Testing
# Generate random data
########################

test_that("GenerateParameter() works", {
  output <- GenerateParameter()
  
  expect_no_error(GenerateParameter())
  expect_no_warning(GenerateParameter())
  expect_no_message(GenerateParameter())
  expect_silent(GenerateParameter())
  
  expect_equal(is.vector(output), TRUE)
  expect_length(GenerateParameter(), 8)
  
})

test_that("GenerateData() works", {
  set.seed(23)
  
  ##DIFFERENT INPUT
  n <- 300
  data <- GenerateData(
    n = n,
    min = 0,
    max = 25,
    randomness = TRUE,
    sorted = FALSE,
    x = NULL,
    params = NULL,
    dgp_scale_only = FALSE
  )
  
  expect_equal(length(data$x), n)
  
  #n and x are NULL
  expect_error(
    GenerateData(
      n = NULL,
      min = 0,
      max = 25,
      randomness = TRUE,
      sorted = FALSE,
      x = NULL,
      params = NULL,
      dgp_scale_only = FALSE
    )
  )
  
  #randomness doesn't change the length
  expect_equal(length(
    GenerateData(
      n = n,
      min = 0,
      max = 25,
      randomness = TRUE,
      sorted = FALSE,
      x = NULL,
      params = NULL,
      dgp_scale_only = FALSE
    )
  ),
  length(
    GenerateData(
      n = n,
      min = 0,
      max = 25,
      randomness = FALSE,
      sorted = FALSE,
      x = NULL,
      params = NULL,
      dgp_scale_only = FALSE
    )
  ))
  
  #distance between x-values when not random
  data <- GenerateData(
    n = n,
    min = 0,
    max = 25,
    randomness = FALSE,
    sorted = FALSE,
    x = NULL,
    params = NULL,
    dgp_scale_only = FALSE
  )
  
  dists <- as.matrix(dist(data$x))
  expect_equal(dists[col(dists) == (row(dists) + 1)],
               rep(data$x[2] - data$x[1], n - 1))
  
  #not sorted
  data_sorted <-
    GenerateData(
      n = n,
      min = 0,
      max = 25,
      randomness = FALSE,
      sorted = TRUE,
      x = NULL,
      params = NULL,
      dgp_scale_only = FALSE
    )
  expect_equal(data$x[order(data$x)],
               data_sorted$x)
  
  #wrong length of parameter vector
  count <- sample(0:50, 1)
  params <- lapply(1:count, function(x)
    runif(1))
  
  expect_error(
    GenerateData(
      n = n,
      min = 0,
      max = 25,
      randomness = FALSE,
      sorted = TRUE,
      x = NULL,
      param_list = params,
      dgp_scale_only = FALSE
    )
  )
})
