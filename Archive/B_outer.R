outerB <-
  function(Z,
           y,
           mu,
           sigma,
           init_method,
           outer_tol,
           sigma_tol,
           maxit_outer,
           maxit_inner_sigma,
           trace = TRUE, ...) {
    # Unpack additional arguments
    list2env(list(...), envir = environment())
    
    # Initialize iteration counts
    outer_i <- 1
    inner_sigma_iterations_sum <- 0
    
    # Initialize trace
    if (trace) {
      cat("\n")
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
        cat("Starting global deviance =",
            sprintf("%.2f", global_deviance_outer_old), "\n"
        )
      }
      
      # Inner iteration for sigma optimization ----
      inner_sigma_results <-
        InnerSigmaB(mu, sigma, maxit_inner_sigma, sigma_tol, trace, y = y, tZ = tZ, Z = Z,
                    global_deviance_old = global_deviance_outer_old)
      list2env(inner_sigma_results, envir = environment())
      #inner_sigma_iterations_sum <-
      #  inner_sigma_iterations_sum + inner_sigma_iterations
      
      # Update Mu with new weights ----
      inner_mu_results <-
        InnerMuB(mu, sigma, trace, y = y, tZ = tZ, Z = Z, 
                 global_deviance_old = global_deviance_sigma)
      list2env(inner_mu_results, envir = environment())
      
      # Check for convergence and plausibility ----
      
      if (trace) {
        global_deviance_outer_chg <-
          global_deviance_mu - global_deviance_outer_old
        formatted_outer_gd <-
          sprintf("%.2f", global_deviance_mu)
        formatted_outer_chg <-
          sprintf("%.2f", global_deviance_outer_chg)
        
        cat("---------------------------------------------------------------------------\n")
        cat(
          "Finished outer it.", outer_i,
          "\nGlobal deviance =", formatted_outer_gd,
          "| Deviance change:", formatted_outer_chg
        )
      }
      
      # Check for convergence ----
      if (isTRUE(all.equal(global_deviance_mu, global_deviance_outer_old, tol = outer_tol))) {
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
          warning("No convergence after ", maxit_outer, " outer iterations.")
        }
        converged <- FALSE
        break
      }
      
      if (trace) {
        cat(
          "------------------------------------------------------------------------\n"
        )
        cat("\n")
      }
      
      global_deviance_outer_old <- global_deviance_mu
      outer_i <- outer_i + 1
    }
    
    # If desired, inform the user about finishing optimization
    if (trace) {
      cat("Optimization algorithm finished after", outer_i, "outer iterations.\n")
      cat("------------------------------------------------------------------------\n")
    }
    # Composing output list ----
    result <-
      list(
        outer_i = outer_i,
        #inner_sigma_iterations_sum = inner_sigma_iterations_sum,
        global_deviance_outer_new = global_deviance_mu,
        beta = beta,
        gamma = gamma,
        mu = mu,
        sigma = sigma,
        converged = converged
      )
    return(result)
  }