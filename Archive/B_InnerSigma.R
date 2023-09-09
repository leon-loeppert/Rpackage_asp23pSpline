##############################
# P-Spline Optimization:
#   Inner Sigma Optimization
#   (Keeping Mu constant)
#   Input for outer iteration
##############################

#' InnerSigma
#' 
#' @description
#' Inner sigma optimization (keeping mu constant). Input for outer iteration.
#' Based on WLS and (Quasi-)Fisher Scoring 
#' + adjustment for iteratively reweighted least squares
#' @noRd
#' @keywords internal
InnerSigmaB <-
  function(mu, sigma, maxit_inner_sigma, sigma_tol, trace, ...) {
    if (trace) {
      cat("---------------------------------------------------------------------------\n")
      cat("Starting inner optimization of sigma while keeping mu constant\n")
      cat("---------------------------------------------------------------------------\n")
    }
    # Unpack additional arguments
    list2env(list(...), envir = environment())

      # Calculate score for sigma
      u_sigma <- SigmaScore(y, mu, sigma)
      
      # Calculate iterative weights and weight matrix for sigma
      w_sigma <- u_sigma ^ 2
      W_sigma <- diag(c(w_sigma))
      
      # Calculate iterative working variable via Fisher Scoring
      z_sigma <- log(sigma) + 1/u_sigma 

      # Update gamma and sigma via WLS and new weight matrix
      tZW_sigma <- tZ %*% W_sigma
      gamma <-
        solve(tZW_sigma %*% Z) %*% tZW_sigma %*% z_sigma
      sigma <-  exp(Z %*% gamma)
      
      global_deviance_new <- -2 * LogLikelihood(y, mu, sigma)
      
      # Check for convergence ----
        global_deviance_chg <- global_deviance_new - global_deviance_old
        formatted_gd <- sprintf("%.2f", global_deviance_new)
        formatted_chg <- sprintf("%.2f", global_deviance_chg)
        
        cat(
          "Global deviance: ", formatted_gd,
          " | Deviance change: ", formatted_chg, "\n", 
          sep = ""
        )
      # Check for plausibility of global deviance ----
        # When global deviance shoots up, there might be a numerical error (e.g., singularity)
        # Algorithm stops such that EstimateSplines() reduces number of knots automatically.
      if(is.nan(global_deviance_new) | abs(global_deviance_new) > abs(global_deviance_old * 10)) {
        if(trace) {
          cat("Convergence problems. Reducing number of knots by 1. Restarting.\n")
          cat("---------------------------------------------------------------------------\n")
        }
        stop("Having problems to converge. Global deviance shooting up in inner sigma iteration. Please reduce number of knots.") 
      }  
      
    
    # Composing output list ----
    result <-
      list(
        sigma = sigma,
        gamma = gamma,
        global_deviance_sigma = global_deviance_new
      )
    return(result)
  }
