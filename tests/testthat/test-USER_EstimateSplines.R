#######################################
# Testing
# B- and P-Spline estimation function
# Final function for the user
#######################################

test_that("EstimateSplines() (the final user function) works", {
  #############################
  
  #B-Spline and P-Splines
  trace <- F
  order_penalty_matrix <- 2
  outer_tol <- 1e-5
  mu_tol <- 1e-5
  sigma_tol <- 1e-5
  maxit_outer <- 200
  maxit_inner_mu <- 50
  maxit_inner_sigma <- 50
  init_lambda_mu <- 0.1
  init_lambda_sigma <- 500
  knot_reduction <- TRUE
  trace <- FALSE
  
  controls_list <-
    list(
      outer_tol,
      mu_tol,
      sigma_tol,
      maxit_outer,
      maxit_inner_mu,
      maxit_inner_sigma,
      init_lambda_mu,
      init_lambda_sigma
    )
  
  names(controls_list) <-
    c(
      "outer_tol",
      "mu_tol",
      "sigma_tol",
      "maxit_outer",
      "maxit_inner_mu",
      "maxit_inner_sigma",
      "init_lambda_mu",
      "init_lambda_sigma"
    )
  
  # Perform 20 random estimations
  for (i in 1:20) {
    n <- sample(50:500, 1)
    
    data <-
      GenerateData(n,
                   randomness = TRUE,
                   min = sample(-10:10, 1),
                   max = sample(30:50, 1)
      )
    z <- data$x
    y <- data$y
    
    # Set parameters: ----
    a <- min(z)
    b <- max(z)
    m <- sample(8:30, 1)
    l <- sample(1:4, 1)
    
    knots <- m
    degree <- l
    quantile_based <- sample(c(FALSE, TRUE), 1)
    penalized <- sample(c(FALSE, TRUE), 1)
    init_method <- sample(c("PWLS", "WLS", "OLS", "samplestats"), 1)
    lambda_criterion <- sample(c("GCV", "GAIC"), 1)
    
    
    model <- 
      suppressWarnings(
        EstimateSplines(
          x = z,
          y = y,
          penalized = penalized,
          knots = knots,
          degree = degree,
          quantile_based = quantile_based,
          init_method = init_method,
          knot_reduction = knot_reduction,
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
          trace = trace
          )
      )
    
    expect_equal(class(model), "SplineEstimation")
    expect_equal(model$type, ifelse(penalized, "P-Spline", "B-Spline"))
    expect_equal(model$N, n)
    expect_equal(
      model$basis_matrix$knots$knots_arrangement,
      ifelse(quantile_based, "quantile-based", "equidistant")
    )
    
    if (penalized) {
      expect_equal(model$penalization_parameters$penalty_matrix$order,
                   order_penalty_matrix)

      expect_equal(model$algorithm$controls, controls_list)
      
      expect_equal(is.null(model$penalization_parameters$location), FALSE)
      expect_equal(is.null(model$penalization_parameters$scale), FALSE)
    }
    rm(model)
  }
})
