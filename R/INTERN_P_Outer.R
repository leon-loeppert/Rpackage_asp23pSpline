###############################
# P-Spline Optimization
# Outer iteration
# Input for EstimatePSpline()
###############################


#' outer_iteration
#' 
#' Outer iteration of the RS P-Spline optimization algorithm. Input for EstimatePSpline() function.
#' @noRd
#' @keywords internal
outerP <-
  function(Z,
           y,
           mu,
           sigma,
           init_method,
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
           ...
           ) {

    # Unpack additional arguments
    list2env(list(...), envir = environment())
    
    # Initialize iteration counts, lambda values and other constants
    outer_i <- 1
    inner_mu_iterations_sum <- 0
    inner_sigma_iterations_sum <- 0

    lambda_mu <- init_lambda_mu
    lambda_sigma <- init_lambda_sigma
    
    miny <- min(y)
    maxy <- max(y)
  
  if (trace) {
    cat("\n")
    # Initialize loop
    attrZ <- attributes(Z)
    d <- attrZ$number_basis_functions
    m <- attrZ$knots
    l <- attrZ$degree
    cat(
      "Optimization algorithm initialized with", init_method,
      "results using", d, "basis functions of degree", l,
      "based on", m, "knots.\n"
    )
  }

    # Calculate outer LLH and GD: 
    LLH_outer_old <- LogLikelihood(y, mu, sigma)
    global_deviance_outer_old <- -2 * LLH_outer_old
    
    # Outer optimization loop ----
    while (TRUE) { # Loop breaks when global deviance between runs converges
      if (trace) {
        cat("\n")
        cat("==============================================================\n")
        cat("          Starting outer optimization - Iteration", outer_i, "\n")
        cat("==============================================================\n")
      }
      
      if(outer_i == 1 & trace) {
        cat(" Starting global deviance =",
            sprintf("%.2f", global_deviance_outer_old), "\n"
        )
      }
      
      # Inner iteration: Mu optimization ----
      inner_mu_results <-
        InnerMuP(
          mu,
          sigma,
          lambda_mu,
          global_deviance_old = global_deviance_outer_old,
          maxit_inner_mu,
          mu_tol,
          trace,
          y = y,
          K = K,
          tZ = tZ,
          Z = Z
        )
      list2env(inner_mu_results, envir = environment())
      
      # Plausability check for global deviance:
      if(abs(global_deviance_mu) > abs(global_deviance_outer_old * 5)) {
        if(trace) {
          cat(" Convergence problems. Reducing number of knots by 1. Restarting.\n")
          cat("---------------------------------------------------------------------------\n")
        }
        stop("Having problems to converge. Please reduce number of knots.") 
      }
      
      inner_mu_iterations_sum <-
        inner_mu_iterations_sum + inner_mu_iterations
      
      # Optimize penalization parameter lambda for Mu by minimizing GAIC/GCV criterion ----
      lambda_mu <-
        FindLambda(
          criterion = lambda_criterion,
          parameter = "mu",
          init_lambda = lambda_mu,
          GAIC_kappa = 2, # To use GAIC. Use log(n) instead for SBC
          trace = trace,
          K = K, w = w_mu, W = W_mu, e = z_mu, tZ = tZ, Z = Z, n = n
        )
      # Check plausibility of lambda
      if(lambda_mu < 0) {
        stop("Negative lambdas not allowed.")
      }

      # Update beta and mu with optimal penalization parameter lambda for mu ----
      tZW_mu <- tZ %*% W_mu
      beta <-
        solve(tZW_mu  %*% Z + (lambda_mu * K)) %*% tZW_mu %*% z_mu
      mu <- Z %*% beta

      # Plausability check for global deviance:
      global_deviance_penal_mu <- -2 * LogLikelihood(y, mu, sigma)
      
      if(abs(global_deviance_penal_mu) > abs(global_deviance_mu * 5)) {
        if(trace) {
          cat(" Convergence problems. Reducing number of knots by 1. Restarting.\n")
          cat("---------------------------------------------------------------------------\n")
        }
        stop("Having problems to converge in outer iteration. Please reduce number of knots.") 
      }
      
      
      if (trace) {
        cat(" Updating beta and mu...\n")
        cat(" Global deviance:",
            sprintf("%.2f", global_deviance_penal_mu),
            "\n")
      }
      
      # Inner iteration for sigma optimization ----
      inner_sigma_results <-
        InnerSigmaP(
          mu,
          sigma,
          lambda_sigma,
          global_deviance_old = global_deviance_penal_mu,
          maxit_inner_sigma,
          sigma_tol,
          trace,
          y = y,
          K = K,
          tZ = tZ,
          Z = Z
        )
      list2env(inner_sigma_results, envir = environment())
      inner_sigma_iterations_sum <-
        inner_sigma_iterations_sum + inner_sigma_iterations
      
      # Plausibility check for global deviance:
      if(abs(global_deviance_sigma) > abs(global_deviance_penal_mu * 10)) {
        if(trace) {
          cat(" Convergence problems. Reducing number of knots by 1. Restarting.\n")
          cat("---------------------------------------------------------------------------\n")
        }
        stop("Having problems to converge in outer iteration. Please reduce number of knots.") 
      }
  
      
      # Optimize penalization parameter lambda for sigma by minimizing GAIC/GCV criterion ----
      lambda_sigma <-
        FindLambda(
          criterion = lambda_criterion,
          parameter = "sigma",
          init_lambda = lambda_sigma,
          GAIC_kappa = 2, # To use GAIC. Use log(n) instead for SBC
          trace = trace,
          K = K, w = w_sigma, W = W_sigma, e = z_sigma, tZ = tZ, Z = Z, n = n
        )
      # Check plausibility of lambda
      if(lambda_sigma < 0) {
        stop("Negative lambdas not allowed.")
      }
      
      # Update gamma and sigma with optimal lambda ----
      tZW_sigma <- tZ %*% W_sigma
      gamma <-
        solve(tZW_sigma %*% Z + (lambda_sigma * K)) %*% tZW_sigma %*% z_sigma
      sigma <- exp(Z %*% gamma)
      
      # Plausibility check for global deviance:
      global_deviance_penal_sigma <- -2 * LogLikelihood(y, mu, sigma)
      if(abs(global_deviance_penal_sigma) > abs(global_deviance_sigma * 5)) {
        if(trace) {
          cat(" Convergence problems. Reducing number of knots by 1. Restarting.\n")
          cat("---------------------------------------------------------------------------\n")
        }
        stop("Having problems to converge. Please reduce number of knots.") 
      }
      
      if (trace) {
        cat(" Updating gamma and sigma...\n")
        cat(" Global deviance:", 
            sprintf("%.2f", global_deviance_penal_sigma), "\n"
        )
      }
      
      # Check for convergence and plausibility ----
      LLH_outer_new <- LogLikelihood(y, mu, sigma)
      global_deviance_outer_new <- -2 * LLH_outer_new
      
      if (trace) {
        global_deviance_outer_chg <-
          global_deviance_outer_new - global_deviance_outer_old
        formatted_outer_gd <-
          sprintf("%.2f", global_deviance_outer_new)
        formatted_outer_chg <-
          sprintf("%.2f", global_deviance_outer_chg)
        
        cat("\n")
        cat("---------------------------------------------------------------------------\n")
        cat(
          "Finished outer it.", outer_i,
          "\nGlobal deviance =", formatted_outer_gd,
          "| Deviance change:", formatted_outer_chg
        )
      }
      
      # Convergence
      if (isTRUE(all.equal(global_deviance_outer_new, global_deviance_outer_old, tolerance = outer_tol))) {
        if (trace) {
          cat("\nModel converged!\n")
        }
        converged <- TRUE
        break
      } else if (trace) {
        cat(" | Model not converged!\n")
      }
      if (outer_i == maxit_outer) {
        if (trace) {
          cat("Maximum number of outer iterations reached.\n")
          cat("------------------------------------------------------------------------\n")
          
        }
        converged <- FALSE
        break
      }
      
      if (trace) {
        cat("---------------------------------------------------------------------------\n")
        cat("\n")
      }
      global_deviance_outer_old <- global_deviance_outer_new
      outer_i <- outer_i + 1
    }
    
    # Check for plausiblity if sigma:
      # Sometimes sigma values shoot up without a significant change in global deviance
      # this happens especially with few observations
      # and leads to wrong estimation; it is recommended to reduce knots then
    upperCI <- mu + 1.96 * sigma
    lowerCI <- mu - 1.96 * sigma
    
    if (any(lowerCI < 10 * miny) | any(upperCI > 10 * maxy)) {
      if(trace) {
        cat("Convergence problems. Unreliable values for sigma.\n",
            "---------------------------------------------------------------------------\n")
      }
      stop("Having problems to converge. Estimated sigma values are too high. Please reduce number of knots.")
    } else if (trace) {
      cat(
        "Optimization algorithm finished after", outer_i, "outer iterations.",
        "\nFinal global deviance:", sprintf("%.4f", global_deviance_outer_new),
        "\n========================================================================\n"
      )
    }    
    
    # Composing output list ----
    result <-
      list(
        outer_i = outer_i,
        inner_mu_iterations_sum = inner_mu_iterations_sum,
        inner_sigma_iterations_sum = inner_sigma_iterations_sum,
        global_deviance_outer_new = global_deviance_outer_new,
        beta = beta,
        gamma = gamma,
        mu = mu,
        sigma = sigma,
        lambda_mu = lambda_mu,
        lambda_sigma = lambda_sigma,
        converged = converged
      )
    return(result)
  }
