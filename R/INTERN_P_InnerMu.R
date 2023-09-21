###############################
# P-Spline Optimization:
#   Inner Mu Optimization
#   (Keeping Sigma constant)
#   Input for outer iteration
###############################

#' InnerMu
#' 
#' Inner mu optimization (keeping sigma constant). Input for outer iteration.
#' @noRd
#' @keywords internal
InnerMuP <-
  function(mu,
           sigma,
           lambda_mu,
           global_deviance_old,
           maxit_inner_mu,
           mu_tol,
           trace,
           ...) {
    
    if (trace) {
      cat("\n")
      cat("---------------------------------------------------------------------------\n")
      cat("Starting inner optimization of mu while keeping sigma constant\n")
      cat(
        "---------------------------------------------------------------------------\n"
      )
    }
    # Unpack additional arguments
    list2env(list(...), envir = environment())

    # Initialize iterator value i and step size psi
    i <- 1
    psi <- 1

    
    # Calculate constants
    lambda_mu_K <- lambda_mu * K
    
    # Starting optimization loop ----
    while (TRUE) {
      # Calculating score for mu
      u_mu <- MuScore(y, mu, sigma)

      # Calculate iterative weights and weight matrix for mu
      w_mu <- u_mu ^ 2
      W_mu <- diag(c(w_mu))
      
      # Calculate iterative working variable
      z_mu <- mu + 1 / u_mu
      
      # Update beta via PWLS estimation
      tZW_mu <- tZ %*% W_mu
      beta <-
        chol2inv(chol(tZW_mu %*% Z + lambda_mu_K)) %*% tZW_mu %*% z_mu
      
      # Recalculate mu
        # To avoid overshooting of max. LLH, the new mu is a weighted average of old and new
      mu <- psi * (Z %*% beta) + (1 - psi) * mu
      
      # Check for plausibility of global deviance ----
        # When global deviance shoots up, there might be a numerical error.
        # Although, the algorithm might converge back to normal values of global deviance,
        # this would take many outer iterations. Due to 'maxit_outer' the estimation would be erroneous.
        # Algorithm stops such that EstimateSplines() reduces number of knots automatically.
      global_deviance_new <- -2 * LogLikelihood(y, mu, sigma)
      if(is.nan(global_deviance_new) | abs(global_deviance_new) > abs(global_deviance_old * 10)) {
        if(trace) {
          cat(" Convergence problems. Reducing number of knots by 1. Restarting.\n")
          cat("---------------------------------------------------------------------------\n")
        }
        stop("Having problems to converge. Global deviance shooting up in inner mu iteration. Please reduce number of knots.") 
      }  
      
      # Check for convergence ----
      if (trace & (i < 6 | i %% 10 == 0)) {
        global_deviance_chg <- global_deviance_new - global_deviance_old
        formatted_gd <- sprintf("%.2f", global_deviance_new)
        formatted_chg <- sprintf("%.2f", global_deviance_chg)

        cat(
          sprintf("%-11s", paste0(" It. ", i, ":")),
          "Global deviance: ", formatted_gd,
          " | Deviance change: ", formatted_chg, "\n", 
          sep = ""
        )
      }
      
      
      if (isTRUE(all.equal(global_deviance_new, global_deviance_old, tolerance = mu_tol))) {
        if (trace) {
          if(i %% 10 != 0 & (i > 5)) {
            global_deviance_chg <- global_deviance_new - global_deviance_old
            formatted_gd <- sprintf("%.2f", global_deviance_new)
            formatted_chg <- sprintf("%.2f", global_deviance_chg)
            
            cat(
              sprintf("%-11s", paste0(" It. ", i, ":")),
              "Global deviance: ", formatted_gd,
              " | Deviance change: ", formatted_chg, "\n", 
              sep = ""
            )
          }
          cat(" Mu converged!\n", sep = "")
        }
        # Break loop when global deviance converges
        break 
      }
      
      if (i == maxit_inner_mu) {
        if (trace) {
          cat("Maximum number of inner iterations reached for mu.")
        }
        # Break loop when maximum number of inner mu iterations was reached
        break
      }
      
      # Store global deviance for next run and update iterator variable
      global_deviance_old <- global_deviance_new
      i <- i + 1
      
      # To avoid overshooting, the Mu is a weighted avg. of old and new value ----
        # psi halves every iteration (up to 5 times)
        # i.e., the new recalculated Sigma gets a lower weight
      if (i < 6) {
        psi <- psi / 2
      }
    }
    
    # Composing output list ----
    result <-
      list(
        mu = mu,
        global_deviance_mu = global_deviance_new,
        z_mu = z_mu,
        w_mu = w_mu,
        W_mu = W_mu,
        inner_mu_iterations = i
      )
    return(result)
  }
