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
InnerSigma <-
  function(mu, sigma, lambda_sigma, maxit_inner_sigma) {
    if (trace) {
      cat("\n")
      cat("---------------------------------------------------------------------------\n")
      cat("Starting inner optimization of sigma while keeping mu constant\n")
      cat("---------------------------------------------------------------------------\n")
    }
    
    # Initialize iterator value i and step size phi
    i <- 1
    phi <- 1
    
    # Calculate LLH and global deviance before updating sigma
    global_deviance_old <- -2 * LogLikelihood(y, mu, sigma)
    
    # Calculate constants
    lambda_sigma_K <- lambda_sigma * K
    
    # Starting optimization loop ----
    while (TRUE) {
      # Calculate score for sigma
      u_sigma <- SigmaScore(y, mu, sigma)
      
      # Calculate sigma iterative weights and weight matrix for sigma
      w_sigma <- u_sigma ^ 2
      W_sigma <- diag(c(w_sigma))
      
      # Calculate iterative working variable
      z_sigma <- log(sigma) + 1 / u_sigma
      
      # Update gamma via PWLS estimation
      tZW_sigma <- tZ %*% W_sigma
      gamma <-
        solve(tZW_sigma %*% Z + lambda_sigma_K) %*% tZW_sigma %*% z_sigma
      
      # Recalculate sigma
        # To avoid overshooting of max. LLH, the new sigma is a weighted average of old and new
      sigma <- phi * exp(Z %*% gamma) + (1 - phi) * sigma
      
      # Check for convergence ----
      global_deviance_new <- -2 * LogLikelihood(y, mu, sigma)
      if(is.nan(global_deviance_new)) {
        stop("Sigma had problems to converge.")
      }
      
      if (trace) {
        global_deviance_chg <- global_deviance_new - global_deviance_old
        formatted_gd <- sprintf("%.2f", global_deviance_new)
        formatted_chg <- sprintf("%.2f", global_deviance_chg)
        
        cat(
          " It. ", i,
          ": Global deviance: ", formatted_gd,
          " | Deviance change: ", formatted_chg, "\n", 
          sep = ""
        )
      }
      
      if (all.equal(global_deviance_new, global_deviance_old, tol = mu_tol) == TRUE) {
        if (trace) {
          cat(" Sigma converged!\n", sep = ""
          )
          # Break loop when global deviance converges
        }
        break
      }
      
      if (i == maxit_inner_sigma) {
        if (trace) {
          cat(" Maximum number of inner iterations reached for sigma.")
        }
        # Break loop when maximum number of inner mu iterations was reached
        break
      }
      
      # Store global deviance for next run and update iterator variable
      global_deviance_old <- global_deviance_new
      i <- i + 1
      
      # To avoid overshooting, the Sigma is a weighted avg. of old and new value ----
      # Phi halves every iteration (up to 5 times)
      # i.e., the new recalculated Sigma gets a lower weight
      if (i < 6) {
        phi <- phi / 2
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
