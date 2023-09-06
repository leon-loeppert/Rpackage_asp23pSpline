#######################################
# Testing
# B- and P-Spline estimation function
# Final function for the user
#######################################

test_that("EstimateSplines() (the final user function) works", {
  
  #----------------Data generating ----
  

  
  
  # Creation of basis matrix: ----
  Z <- CreateBasis(z, a, b, m, l,
                   quantile_based = FALSE)
  
  
  #----------------------
  #############################
  
  #B-Spline and P-Splines
  
  for(i in 1:20) {
    
    n <- sample(200:600,1)
    
    data <- GenerateData(n, randomness = TRUE, min = 0, max = 25)
    z <- data$x 
    y <- data$y
    
    # Set parameters: ----
    a <- min(z) # left border; recommended to set min(z)
    b <- max(z) # right border; recommended to set max(z)
    m <- sample(1:30,1) # number of knots 
    l <- sample(1:4,1) # degree of the Basis Functions
    
    lower = a # Lower bound of basis functions
    upper = b # Upper bound of basis functions
    knots = m # number of knots
    degree = l # degree of basis function
    quantile_based = ifelse(sample(0:1,1) == 0,FALSE,TRUE) # If FALSE, equidistant knots are created
    spline_type = ifelse(sample(0:1,1) == 0,"P","B") # "B" or "P"-Spline
    which_sample_method = sample(1:3,1)
    init_method = ifelse( which_sample_method == 1, "lmls", 
                         ifelse(which_sample_method == 2, "ols", "sample_statistics")) # Only for P-Spline: "lmls", "ols", "sample_statistics" (mean and sd), and "estimation_result" from previous estimations (e.g. B-Spline)
    estimation_result = NULL # does only have to be specified if init_method == "estimation_result"
    # Controls that do not have to be changed and are working well on default:
    outer_tol = 1e-5
    mu_tol = 1e-5
    sigma_tol = 1e-5
    maxit_outer = 20
    maxit_inner_mu = 1000
    maxit_inner_sigma = 1000
    lambda_criterion = ifelse(sample(0:1,1) = 0, "AIC", "GAIC")
    init_lambda_mu = 0.5
    init_lambda_sigma = 100
    trace = F
    order_penalty_matrix = 2
  
    b1 <- EstimateSplines(z,y,
                          lower,upper,knots,degree,quantile_based,spline_type,
                          init_method, estimation_result,
                          outer_tol,mu_tol, sigma_tol, maxit_outer,maxit_inner_mu,
                          maxit_inner_sigma, lambda_criterion, init_lambda_mu,
                          init_lambda_sigma, trace, order_penalty_matrix )
    
    expect_silent(EstimateSplines(z,y,
                                  lower,upper,knots,degree,quantile_based,spline_type,
                                  init_method, estimation_result,
                                  outer_tol,mu_tol, sigma_tol, maxit_outer,maxit_inner_mu,
                                  maxit_inner_sigma, lambda_criterion, init_lambda_mu,
                                  init_lambda_sigma, trace, order_penalty_matrix ))

    expect_equal(class(b1),"SplineEstimation")
    expect_equal(b1$type,ifelse(spline_type == "P","P-Spline","B-Spline"))
    expect_equal(b1$N,n)
    expect_equal(b1$basis_matrix$number_basis_functions,l+m-1)
    expect_equal(b1$basis_matrix$knots$knots_arrangement, ifelse(quantile_based,"quantile-based","equidistant"))
    
    if(spline_type == "P") {
      
      expect_equal(b1$penalization_parameters$penalty_matrix$order,order_penalty_matrix)
      expect_equal(b1$basis_matrix$number_basis_functions,l+m-1)
      
      
      controls_list <- list(outer_tol,mu_tol, sigma_tol, maxit_outer,maxit_inner_mu,
           maxit_inner_sigma, init_lambda_mu,
           init_lambda_sigma)
      names(controls_list) <- c("outer_tol","mu_tol", "sigma_tol", "maxit_outer","maxit_inner_mu",
                               "maxit_inner_sigma", "init_lambda_mu", "init_lambda_sigma")
      expect_equal(b1$algorithm$controls,controls_list)
      
      expect_equal(is.null(b1$penalization_parameters$location),FALSE)
      expect_equal(is.null(b1$penalization_parameters$scale),FALSE)
    }
    
  }
  
  
  
})
