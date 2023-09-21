##############################
# P-Spline Optimization:
#   Inner Sigma Optimization
#   (Keeping Mu constant)
#   Input for outer iteration
##############################

#' InnerSigma
#' 
#' Inner sigma optimization (keeping mu constant). Input for outer iteration.
#' @noRd
#' @keywords internal
InnerSigmaP <-
  function(mu,
           sigma,
           lambda_sigma,
           global_deviance_old,
           maxit_inner_sigma,
           sigma_tol,
           trace,
           ...) {
    
    if (trace) {
      cat("\n")
      cat("---------------------------------------------------------------------------\n")
      cat("Starting inner optimization of sigma while keeping mu constant\n")
      cat("---------------------------------------------------------------------------\n")
    }

    # Unpack additional arguments
    list2env(list(...), envir = environment())
    
    # Initialize iterator value i and step size psi
    i <- 1
    psi <- 1
    
    
    # Calculate constants
    lambda_sigma_K <- lambda_sigma * K
    
    # Starting optimization loop ----
    while (TRUE) {
      # Calculate score for log sigma
      u_sigma <- LogSigmaScore(y, mu, sigma)
      
      # Calculate sigma iterative weights and weight matrix for sigma
      w_sigma <- u_sigma ^ 2
      W_sigma <- diag(c(w_sigma))
      
      # Calculate iterative working variable
      z_sigma <- log(sigma) + 1 / u_sigma
      
      # Update gamma via PWLS estimation
      tZW_sigma <- tZ %*% W_sigma
      gamma <-
        chol2inv(chol(tZW_sigma %*% Z + lambda_sigma_K)) %*% tZW_sigma %*% z_sigma
      
      # Recalculate sigma
        # To avoid overshooting of max. LLH, the new sigma is a weighted average of old and new
      sigma <- psi * exp(Z %*% gamma) + (1 - psi) * sigma
      
      # Check for plausibility of global deviance ----
        # When global deviance shoots up, there might be a numerical error.
        # Although, the algorithm might converge back to normal values of global deviance,
        # this would take many outer iterations. Due to 'maxit_outer' the estimation would be erroneous.
        # Algorithm stops such that EstimateSplines() reduces number of knots automatically.
      global_deviance_new <- -2 * LogLikelihood(y, mu, sigma)
      
      if(is.nan(global_deviance_new) | abs(global_deviance_new) > abs(global_deviance_old * 5)) {
        if(trace) {
          cat(" Convergence problems. Reducing number of knots by 1. Restarting.\n")
          cat("---------------------------------------------------------------------------\n")
        }
        stop("Having problems to converge. Global deviance shooting up in inner sigma iteration. Please reduce number of knots.") 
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
      
      if (isTRUE(all.equal(global_deviance_new, global_deviance_old, tol = sigma_tol))) {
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
          cat(" Sigma converged!\n", sep = ""
          )
          # Break loop when global deviance converges
        }
        break
      }
      
      if (i == maxit_inner_sigma) {
        if (trace) {
          cat("Maximum number of inner iterations reached for sigma.")
        }
        # Break loop when maximum number of inner mu iterations was reached
        break
      }
      
      # Store global deviance for next run and update iterator variable
      global_deviance_old <- global_deviance_new
      i <- i + 1
      
      # To avoid overshooting, the Sigma is a weighted avg. of old and new value ----
      # psi halves every iteration (up to 5 times)
      # i.e., the new recalculated Sigma gets a lower weight
      if (i < 6) {
        psi <- psi / 2
      }
    }
    
    # Composing output list ----
    result <-
      list(
        sigma = sigma,
        global_deviance_sigma = global_deviance_new,
        z_sigma = z_sigma,
        w_sigma = w_sigma,
        W_sigma = W_sigma,
        inner_sigma_iterations = i
      )
    return(result)
  }
