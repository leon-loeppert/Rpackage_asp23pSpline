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
    maxit_outer = 25, maxit_inner_mu = 80, maxit_inner_sigma = 80,
    lambda_criterion = "GAIC",
    max_lambda_mu = 20, max_lambda_sigma = 1e8, lambda_optim_step = 2,
    trace = TRUE,
    simstudy = FALSE,
    Z_to_env = TRUE,
    order_penalty_matrix = 2
  ) {
    m_init <- m
    z <- x
    
    # Input validation
    if(length(x) != length(y)) {
      stop("Lengths of x and y differ.")
    }
    if(length(x) < 100 & simstudy == FALSE) {
      warning("It is recommended to use more than 100 observations.")
    }
    if(!(init_method %in% c("lmls", "ols", "sample_statistics", "estimation_result"))) {
      stop("\"init_method\" must be one of \"lmls\", \"ols\",  
           \"sample_statistics\" or \"estimation_result\"..")
    }
    if(lambda_optim_step < 0.1) {
      stop("\"lambda_optim_step\" must larger than 0.1.")
    }
    
    # Creation of basis matrix: ----
    if(init_method == "estimation_result") {
      if(is.null(estimation_result)) {
        stop("When \"estimation_result\" is choosen as initialization method, 
        an estimation_result has to be provided.")
      }
      Z <<- estimation_result$basis_matrix$Z
    } else {
      if(!is.null(estimation_result)) {
        warning("Since initialization method is not \"estimation_result\", the \"estimation_result\" input will be ignored.")
      }
      Z <<- CreateBasis(z, a, b, m, l)
    }
    
    if(Z_to_env) {
      Z_init <- Z
    }

    # Calculation of B-Spline: ----
    if(spline_type == "B") {
      estimation <-
        tryCatch(
          EstimateBSpline(Z, y),
          error = function(e) {
          # When facing error or warning (no convergence): reduce number of knots by 1
            while (m > 1) {
              m <- m - 1
              Z <<- CreateBasis(z, a, b, m, l)
              tryCatch({
                estimation <- EstimateBSpline(Z, y)
                break # if no error or warning, loop will break here and return estimation output
              },
              error = function(e) {},
              warning = function(w) {}
              # if no break is reached, i.e. m will be further reduced
              )
            }
            return(estimation)
          }, 
          # same procedure on warnings:
          warning = function(w) {
            while (m > 1) {
              m <- m - 1
              Z <<- CreateBasis(z, a, b, m, l)
              tryCatch({
                estimation <- EstimateBSpline(Z, y)
                break # if no error or warning, loop will break here and return estimation output
              },
              error = function(e) {},
              warning = function(w) {}
              )
            }
            return(estimation)
          }
        )
    # Calculation of P-Spline: ----
    } else if (spline_type == "P") {
        estimation <-
          tryCatch(
            {
              EstimatePSpline(
              Z = Z, y = y,
              init_method = init_method, 
              estimation_result = estimation_result,
              outer_tol = outer_tol, mu_tol = mu_tol, sigma_tol = sigma_tol, 
              maxit_outer = maxit_outer, maxit_inner_mu = maxit_inner_mu, maxit_inner_sigma = maxit_inner_sigma,
              lambda_criterion = lambda_criterion,
              max_lambda_mu = max_lambda_mu, max_lambda_sigma = max_lambda_sigma, 
              lambda_optim_step = lambda_optim_step,
              trace = trace,
              order_penalty_matrix = order_penalty_matrix
              )
              },
              error = function(e) {
                # When facing numerical computation error: reduce number of knots by 1
                while (m > 2) {
                  m <- m - 1
                  Z <<- CreateBasis(z, a, b, m, l)
                  tryCatch({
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
                        trace = trace,
                        order_penalty_matrix = order_penalty_matrix
                        )
                    break # if no error or warning, loop will break here and return estimation output
                  },
                  error = function(e) {
                  },
                  warning = function(w) {
                  }
                  # if no break is reached, i.e. m will be further reduced
                  )
                }
                return(estimation)
              }
          )
    } else {
      stop("\"spline_type\" type must be one of \"P\" or \"B\" which stands for \"P-Spline\" or \"B-Spline\" respectively.")
    }
    
    # Final check if estimation was successful
    if(class(estimation) != "SplineEstimation") {
      stop("Error in P-Spline estimation. Number of observations probably too low.")
    } else {
      m <- estimation$basis_matrix$knots
      if(m_init != m) {
        warning_text <- 
          paste0("The inital number of knots m = ", m_init, " was too large and led to numerical problems ",
                 "It was automatically reduced to m = ", m, " knots and the Z-matrix was recalculated. ")
        if(Z_to_env) {
          warning_text <-
            paste0(
              warning_text,
              "You can access the initial and adjusted Z-matrices in the global environment."
          ) 
        } else {
          warning_text <-
            paste0(
              warning_text,
              "You can access it in the estimation output.")
        }
        warning(warning_text)
        
        estimation$algorithm$init_knots <- m_init
      }
    }
    
    # If desired, assign Z-matrices to global environment
    if (Z_to_env == TRUE) {
      assign("Z", Z, envir = globalenv())
      assign("Z_init", Z_init, envir = globalenv())
    }
    
    
    return(estimation)
  }
