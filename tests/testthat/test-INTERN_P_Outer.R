###############################
# Testing
# P-Spline Optimization
# Outer iteration
# Input for EstimatePSpline()
###############################

test_that("Outer() works", {
  #--------Data preprocessing--------------
  set.seed(123)
  n <- sample(400, 1)
  data <-
    GenerateData(
      n,
      randomness = TRUE,
      min = 0,
      max = 25,
      sorted = TRUE
    )
  z <- data$x
  y <- data$y
  # Set parameters: ----
  a <- min(z) # left border; recommended to set min(z)
  b <- max(z) # right border; recommended to set max(z)
  knots <- round(runif(1, 10, 20)) # number of knots
  degree <- round(runif(1, 1, 3)) # degree of the Basis Functions
  d <- knots + degree - 1
  
  #----------------------
  lower <- min(z) # Lower bound of basis functions
  upper <- max(z) # Upper bound of basis functions
  init_method <-
    c("PWLS", "WLS", "OLS", "samplestats", "B")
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
  quantile_based <- FALSE
  
  # Creation of basis matrix: ----
  Z <-
    CreateBasis(z, a, b, knots, degree, quantile_based = quantile_based)
  
  #----------------------
  
  initialization <-
    InitializeOptim(
      Z,
      y,
      penalized = TRUE,
      init_method[1],
      trace,
      order_penalty_matrix = order_penalty_matrix,
      init_lambda_mu = init_lambda_mu,
      init_lambda_sigma = init_lambda_sigma,
      knots = knots,
      degree = degree,
      d = d,
      quantile_based = quantile_based,
      outer_tol = outer_tol,
      maxit_outer = maxit_outer,
      n = n
    )
  list2env(initialization, envir = environment())
  
  
  res <- outerP(
    Z,
    y,
    mu,
    sigma,
    init_method[1],
    outer_tol,
    mu_tol,
    sigma_tol,
    maxit_outer,
    maxit_inner_mu,
    maxit_inner_sigma,
    lambda_criterion,
    init_lambda_mu,
    init_lambda_sigma,
    trace,
    knot_reduction = TRUE,
    tZ = tZ,
    K = K,
    n = n
  )
  
  expect_equal(is.list(res), TRUE)
})
