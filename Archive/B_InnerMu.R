###############################
# P-Spline Optimization:
#   Inner Mu Optimization
#   (Keeping Sigma constant)
#   Input for outer iteration
###############################

#' InnerMu
#' 
#' @description
#' Inner mu optimization (keeping sigma constant). Input for outer iteration.
#' Based on WLS and (Quasi-)Fisher Scoring
#' + adjustment for iteratively reweighted least squares
#' @noRd
#' @keywords internal
InnerMuB <-
  function(mu, sigma, trace, ...) {
    if (trace) {
      cat("---------------------------------------------------------------------------\n")
      cat("Updating beta and mu with new weights from sigma optimization...\n")
    }
    # Unpack additional arguments
    list2env(list(...), envir = environment())

    # Updating Mu with new weights ----
      # Calculate weights for mu
      W_mu <- diag(1/c(sigma^2))
      
      # Update beta and mu via WLS and new weights
      tZW_mu <- tZ %*% W_mu
      beta <-
        solve(tZW_mu %*% Z) %*% tZW_mu %*% y
      mu <- Z %*% beta
      
      # Check for plausibility of global deviance ----
        # When global deviance shoots up, there might be a numerical error (e.g., singularity)
        # Algorithm stops such that EstimateSplines() reduces number of knots automatically.
      global_deviance_new <- -2 * LogLikelihood(y, mu, sigma)
      if(is.nan(global_deviance_new) | abs(global_deviance_new) > abs(global_deviance_old * 10)) {
        if(trace) {
          cat("Convergence problems. Reducing number of knots by 1. Restarting.\n")
          cat("---------------------------------------------------------------------------\n")
        }
        stop("Having problems to converge. Global deviance shooting up in inner mu iteration. Please reduce number of knots.") 
      }  
      
      # Check for convergence ----
      if (trace) {
        global_deviance_chg <- global_deviance_new - global_deviance_old
        formatted_gd <- sprintf("%.2f", global_deviance_new)
        formatted_chg <- sprintf("%.2f", global_deviance_chg)

        cat(
          "Global deviance: ", formatted_gd,
          " | Deviance change: ", formatted_chg, "\n", 
          sep = ""
        )
      }
    
    # Composing output list ----
    result <-
      list(
        mu = mu,
        beta = beta,
        global_deviance_mu = global_deviance_new
      )
    return(result)
  }

