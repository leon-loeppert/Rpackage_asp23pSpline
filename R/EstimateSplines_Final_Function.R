# Final user function

EstimateSplines <- 
  function(
    x, y, 
    a = min(x), b = max(x),
    m = 40, l = 3,
    spline_type = "P", # @ user has to specify these three arguments (mandatory!!)
    init_method = "lmls", 
    estimation_result = NULL,
    outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-5, 
    maxit_outer = 40, maxit_inner_mu = 80, maxit_inner_sigma = 100,
    lambda_criterion = "GAIC",
    max_lambda_mu = 20, max_lambda_sigma = 1e8, 
    lambda_optim_step = 2,
    trace = TRUE
  ) {
    
    z <- x
    
    # Creation of basis matrix: ----
    if(init_method == "estimation_result") {
      Z <- estimation_result$basis_matrix$Z
    } else {
      Z <- CreateBasis(z, a, b, m, l)
    }
    
    if(spline_type == "B") {
      estimation <- 
        EstimateBSpline(Z, y)
        
    } 
    else if (spline_type == "P") {
      estimation <- 
        EstimatePSpline(
          Z = Z, y = y,
          init_method = init_method, 
          estimation_result = estimation_result,
          outer_tol = outer_tol, mu_tol = mu_tol, sigma_tol = sigma_tol, 
          maxit_outer = maxit_outer, maxit_inner_mu = maxit_inner_mu, maxit_inner_sigma = maxit_inner_sigma,
          lambda_criterion = lambda_criterion,
          max_lambda_mu = max_lambda_mu, max_lambda_sigma = max_lambda_sigma, 
          lambda_optim_step = lambda_optim_step,
          trace = trace
        )
    } 
    else {
      stop("\"spline_type\" type must be one of \"P\" or \"B\" which stands for \"P-Spline\" or \"B-Spline\" respectively.")
    }
    
    # Define methods
    

    
    return(estimation)
  }
