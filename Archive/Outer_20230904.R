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
outer_iteration <-
  function(Z,
           y,
           init_method,
           outer_tol,
           mu_tol,
           sigma_tol,
           maxit_outer,
           maxit_inner_mu,
           maxit_inner_sigma,
           lambda_criterion,
           max_lambda_mu,
           max_lambda_sigma,
           lambda_optim_step,
           trace) {
    # Initialize iteration counts
    outer_i <- 1
    
    inner_mu_iterations_sum <- 0
    inner_sigma_iterations_sum <- 0
    
    min_lambda_mu <- 0
    min_lambda_sigma <- 0
    
    last_lambda <- 0
    last_lambda <- 0
    
    # Outer optimization loop ----
    while (TRUE) { # Loop breaks when global deviance between runs converges
      if (trace) {
        cat("\n")
        cat("==============================================================\n")
        cat("          Starting outer optimization - Iteration", outer_i, "\n")
        cat("==============================================================\n")
      }
      
      # Calculate outer LLH and GD: 
      LLH_outer_old <- LogLikelihood(y, mu, sigma)
      global_deviance_outer_old <- -2 * LLH_outer_old
      
      if (trace) {
        cat("\n")
        # Initialize loop
        if (outer_i == 1) {
          attrZ <- attributes(Z)
          d <- attrZ$number_basis_functions
          m <- attrZ$knots
          l <- attrZ$degree
          cat(
            " Optimization algorithm initialized with", init_method,
            "results using", d, "basis functions of degree", l,
            "based on", m, "knots.\n"
          )
        }
        cat(" Starting global deviance =",
            sprintf("%.2f", global_deviance_outer_old), "\n"
            )
      }
      
      # Inner iteration: Mu optimization ----
      environment(InnerMu) <- environment()
      inner_mu_results <-
        InnerMu(mu, sigma, lambda_mu, maxit_inner_mu)
      list2env(inner_mu_results, envir = environment())
      
      inner_mu_iterations_sum <-
        inner_mu_iterations_sum + inner_mu_iterations
      
      # Optimize penalization parameter lambda for Mu by minimizing GAIC/GCV criterion ----
      environment(FindLambda) <- environment()
      lambda_mu <-
        FindLambda(
          criterion = lambda_criterion,
          parameter = "mu",
          last_lambda = lambda_mu,
          # Range in which optimal lambda is searched
          min_lambda = min_lambda_mu, 
          max_lambda = max_lambda_mu, 
          GAIC_kappa = 2, # To use GAIC. Use log(n) instead for SBC
          trace = trace
        )
      
      # To speed up Lambda optimization the initially set optimization interval of lambda [0, max_lambda_mu]
      # will be narrowed down after one optimal lambda is found.
      # The interval is symmetric around the optimal lambda 
      # and its width depends on the automatically decaying 'lambda_optim_step'
      # However, for Mu it is at minimum "lambda +/- 0.1" since especially here the values of lambda tend to be very small. 
      # Thus, a relative interval might be too small
      lambda_mu_interval <-
        max(c(lambda_mu * lambda_optim_step), 0.1)
      
      max_lambda_mu <- lambda_mu + lambda_mu_interval
      min_lambda_mu <- lambda_mu - lambda_mu_interval
      
      # Update beta and mu with optimal penalization param. lambda for mu ----
      tZW_mu <- tZ %*% W_mu
      beta <-
        solve(tZW_mu  %*% Z + (lambda_mu * K)) %*% tZW_mu %*% z_mu
      mu <- Z %*% beta
      global_deviance_penal_mu <- -2 * LogLikelihood(y, mu, sigma)
      if (trace) {
        cat(" Updating beta and mu...\n")
        cat(" Global deviance:",
            sprintf("%.2f", global_deviance_penal_mu),
            "\n")
      }
      
      # Inner iteration for sigma optimization ----
      environment(InnerSigma) <- environment()
      inner_sigma_results <-
        InnerSigma(mu, sigma, lambda_sigma, maxit_inner_sigma)
      list2env(inner_sigma_results, envir = environment())
      inner_sigma_iterations_sum <-
        inner_sigma_iterations_sum + inner_sigma_iterations
      
      # Optimize penalization parameter lambda for sigma by minimizing GAIC/GCV criterion ----
      lambda_sigma <-
        FindLambda(
          criterion = lambda_criterion,
          parameter = "sigma",
          last_lambda = lambda_sigma,
          # Range in which optimal lambda is searched
          min_lambda = min_lambda_sigma,
          max_lambda = max_lambda_sigma,
          GAIC_kappa = 2, # To use GAIC. Use log(n) instead for SBC
          trace = trace
        )
      
      # To speed up Lambda optimization the  optimization interval of lambda
      # will be narrowed down after one optimal lambda is found.
      lambda_sigma_interval <- lambda_sigma * lambda_optim_step
      max_lambda_sigma <- lambda_sigma + lambda_sigma_interval
      min_lambda_sigma <- lambda_sigma - lambda_sigma_interval
      
      # Update gamma and sigma with optimal lambda ----
      tZW_sigma <- tZ %*% W_sigma
      gamma <-
        solve(tZW_sigma %*% Z + (lambda_sigma * K)) %*% tZW_sigma %*% z_sigma
      sigma <- exp(Z %*% gamma)
      
      if (trace) {
        global_deviance_penal_sigma <- -2 * LogLikelihood(y, mu, sigma)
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
      
      # Plausability
      if(abs(global_deviance_outer_new) > abs(global_deviance_outer_old * 100)) {
        # When global deviance shoots up, there might be a numerical error.
        # Although, the algorithm might converge back to normal values of global deviance,
        # this would take many outer iterations. Due to 'maxit_outer' the estimation would be erroneous.
        # Algorithm stops such that EstimateSplines() reduces number of knots automatically.
        stop("Having problems to converge. Please reduce number of knots.") 
      }
      
      # Convergence
      if (all.equal(global_deviance_outer_new, global_deviance_outer_old, tol = outer_tol) == TRUE) {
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
        }
        converged <- FALSE
        break
      }
      
      if (trace) {
        cat(
          "---------------------------------------------------------------------------\n"
        )
        cat("\n")
      }
      
      # Automatic decay (halving) of lambda_optim_step, i.e. the lambda_interval gets narrower ----
      # each outer run (max. 4 times!); speeds up optimization
      if (outer_i < 5) {
        lambda_optim_step <- lambda_optim_step / 2
      }
      
      outer_i <- outer_i + 1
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
