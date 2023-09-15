################################
# Testing
# P-Spline estimation function
# Input for EstimateSplines()
################################


test_that("EstimatePSpline() works", {
  set.seed(1234)
  n = 300
  #--------Data preprocessing--------------
  data <-
    GenerateData(
      n,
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
  m <- 5 # number of knots
  l <- 3 # degree of the Basis Functions
  
  # Creation of basis matrix: ----
  Z <- CreateBasis(z = x, a, b, m, l, quantile_based = FALSE)
  #----------------------
  
  
  
  lower <- a # Lower bound of basis functions
  upper <- b # Upper bound of basis functions
  knots <- m # number of knots
  degree <- l # degree of basis function
  quantile_based = FALSE # If FALSE, equidistant knots are created
  penalized <- F
  init_method <-
    c("PWLS", "WLS", "OLS", "samplestats", "B")
  estimation_result = NULL # does only have to be specified if init_method == "estimation_result"
  # Controls that do not have to be changed and are working well on default:
  outer_tol <- 1e-5
  mu_tol <- 1e-5
  sigma_tol <- 1e-5
  maxit_outer <- 200
  maxit_inner_mu <- 50
  maxit_inner_sigma <- 50
  lambda_criterion <- "GAIC"
  init_lambda_mu <- 0.1
  init_lambda_sigma <- 500
  trace <- FALSE
  order_penalty_matrix <- 2
  
  ##DIFFERENT INIT_METHODS
  for (i in 1:5) {
    res <- suppressWarnings(
      EstimatePSpline(
        x,
        y,
        knots = m,
        degree,
        quantile_based = quantile_based,
        init_method = init_method[i],
        outer_tol = outer_tol,
        mu_tol = mu_tol,
        sigma_tol = sigma_tol,
        maxit_outer = maxit_outer,
        maxit_inner_mu = maxit_inner_mu,
        maxit_inner_sigma = maxit_inner_sigma,
        lambda_criterion = lambda_criterion,
        init_lambda_mu = init_lambda_mu,
        init_lambda_sigma = init_lambda_sigma,
        order_penalty_matrix = order_penalty_matrix,
        trace = trace,
        knot_reduction = TRUE,
        n = n
      )
    )
    expect_s3_class(res, "SplineEstimation")
  }
  
  ##DIFFERENT INPUT
  res <- EstimatePSpline(
    x = x,
    y = y,
    quantile_based = quantile_based,
    knots = knots,
    degree = degree,
    init_method = init_method[1],
    estimation_result = estimation_result,
    outer_tol = outer_tol,
    mu_tol = mu_tol,
    sigma_tol = sigma_tol,
    maxit_outer = maxit_outer,
    maxit_inner_mu = maxit_inner_mu,
    maxit_inner_sigma = maxit_inner_sigma,
    lambda_criterion = "GCV",
    init_lambda_mu = init_lambda_mu,
    init_lambda_sigma = init_lambda_sigma,
    trace = trace,
    order_penalty_matrix = order_penalty_matrix,
    knot_reduction = TRUE,
    n = n
  )
  expect_s3_class(res, "SplineEstimation")
  
  res <- EstimatePSpline(
    x = x,
    y = y,
    quantile_based = quantile_based,
    knots = knots,
    degree = degree,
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
    order_penalty_matrix = order_penalty_matrix,
    knot_reduction = TRUE,
    n = n
  )
  expect_s3_class(res, "SplineEstimation")
  
  res <- EstimatePSpline(
    x = x,
    y = y,
    quantile_based = quantile_based,
    knots = knots,
    degree = degree,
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
    order_penalty_matrix = order_penalty_matrix,
    knot_reduction = TRUE,
    n = n
  )
  expect_s3_class(res, "SplineEstimation")
  
  expect_error(
    EstimatePSpline(
      x = x,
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
      order_penalty_matrix = 0,
      knot_reduction = TRUE,
      n = n
    )
  )
  
  expect_error(
    EstimatePSpline(
      x = x,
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
      order_penalty_matrix = order_penalty_matrix,
      knot_reduction = TRUE,
      n = n
    )
  )
  
})
