################################
# Testing
# P-Spline estimation function
# Input for EstimateSplines()
################################


test_that("EstimatePSpline() works", {
  set.seed(123)
  n = 300
  #--------Data preprocessing--------------
  data <-
    GenerateData(
      n,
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
  m <- 20 # number of knots
  l <- 3 # degree of the Basis Functions
  
  # Creation of basis matrix: ----
  Z <- CreateBasis(z, a, b, m, l, quantile_based = FALSE)
  #----------------------
  
  
  
  lower = min(z) # Lower bound of basis functions
  upper = max(z) # Upper bound of basis functions
  knots = 20 # number of knots
  degree = 3 # degree of basis function
  quantile_based = FALSE # If FALSE, equidistant knots are created
  spline_type = "P" # "B" or "P"-Spline
  init_method <-
    c("lmls", "ols", "sample_statistics", "estimation_result")
  estimation_result = NULL # does only have to be specified if init_method == "estimation_result"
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
  order_penalty_matrix = 2
  
  ##DIFFERENT INIT_METHODS
  for (i in 1:4) {
    if (i == 4) {
      expect_error(
        suppressWarnigs(EstimatePSpline(
          Z = Z,
          y = y,
          init_method = init_method[i],
          estimation_result = estimation_result,
          outer_tol = outer_tol,
          mu_tol = mu_tol,
          sigma_tol = sigma_tol,
          maxit_outer = maxit_outer,
          maxit_inner_mu = maxit_inner_mu,
          maxit_inner_sigma = maxit_inner_sigma,
          lambda_criterion = lambda_criterion,
          init_lambda_mu = init_lambda_mu,
          init_lambda_sigma = init_lambda_sigma,
          trace = trace,
          order_penalty_matrix = order_penalty_matrix
        )
      ))
    }
    else {
      res <- suppressWarnings(EstimatePSpline(
        Z = Z,
        y = y,
        init_method = init_method[i],
        estimation_result = estimation_result,
        outer_tol = outer_tol,
        mu_tol = mu_tol,
        sigma_tol = sigma_tol,
        maxit_outer = maxit_outer,
        maxit_inner_mu = maxit_inner_mu,
        maxit_inner_sigma = maxit_inner_sigma,
        lambda_criterion = lambda_criterion,
        init_lambda_mu = init_lambda_mu,
        init_lambda_sigma = init_lambda_sigma,
        trace = trace,
        order_penalty_matrix = order_penalty_matrix
      ))
      expect_s3_class(res, "SplineEstimation")
    }
  }
  
  ##DIFFERENT INPUT
  res <- EstimatePSpline(
    Z = Z,
    y = y,
    init_method = init_method[1],
    estimation_result = estimation_result,
    outer_tol = outer_tol,
    mu_tol = mu_tol,
    sigma_tol = sigma_tol,
    maxit_outer = maxit_outer,
    maxit_inner_mu = maxit_inner_mu,
    maxit_inner_sigma = maxit_inner_sigma,
    lambda_criterion = "GAIC",
    init_lambda_mu = 1,
    init_lambda_sigma = init_lambda_sigma,
    trace = trace,
    order_penalty_matrix = order_penalty_matrix
  )
  expect_s3_class(res, "SplineEstimation")
  
  res <- EstimatePSpline(
    Z = Z,
    y = y,
    init_method = init_method[2],
    estimation_result = estimation_result,
    outer_tol = outer_tol,
    mu_tol = mu_tol,
    sigma_tol = 2,
    maxit_outer = maxit_outer,
    maxit_inner_mu = 2,
    maxit_inner_sigma = maxit_inner_sigma,
    lambda_criterion = "GCV",
    init_lambda_mu = 1,
    init_lambda_sigma = init_lambda_sigma,
    trace = trace,
    order_penalty_matrix = order_penalty_matrix
  )
  expect_s3_class(res, "SplineEstimation")
  
  res <- EstimatePSpline(
    Z = Z,
    y = y,
    init_method = init_method[2],
    estimation_result = estimation_result,
    outer_tol = outer_tol,
    mu_tol = mu_tol,
    sigma_tol = 2,
    maxit_outer = maxit_outer,
    maxit_inner_mu = 200,
    maxit_inner_sigma = maxit_inner_sigma,
    lambda_criterion = "GCV",
    init_lambda_mu = 1,
    init_lambda_sigma = init_lambda_sigma,
    trace = trace,
    order_penalty_matrix = order_penalty_matrix
  )
  expect_s3_class(res, "SplineEstimation")
  
  expect_error(
    EstimatePSpline(
      Z = Z,
      y = y,
      init_method = init_method[2],
      estimation_result = estimation_result,
      outer_tol = outer_tol,
      mu_tol = mu_tol,
      sigma_tol = 2,
      maxit_outer = maxit_outer,
      maxit_inner_mu = 200,
      maxit_inner_sigma = maxit_inner_sigma,
      lambda_criterion = "GCV",
      init_lambda_mu = 1,
      init_lambda_sigma = init_lambda_sigma,
      trace = trace,
      order_penalty_matrix = 0
    )
  )
  
  expect_error(
    EstimatePSpline(
      Z = Z,
      y = y[1:100],
      init_method = init_method[4],
      estimation_result = estimation_result,
      outer_tol = outer_tol,
      mu_tol = mu_tol,
      sigma_tol = 2,
      maxit_outer = maxit_outer,
      maxit_inner_mu = 200,
      maxit_inner_sigma = maxit_inner_sigma,
      lambda_criterion = "GCV",
      init_lambda_mu = 1,
      init_lambda_sigma = init_lambda_sigma,
      trace = trace,
      order_penalty_matrix = order_penalty_matrix
    )
  )
  
})
