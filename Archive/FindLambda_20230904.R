###############################
# P-Spline Optimization:
#   Finding optimal lambda
#   (Penalization Parameter)
#   by minimizing GAIC or GCV
#   Generic for Mu and Sigma
#   Input for outer iteration
###############################

#' FindLambda
#' 
#' Finding optimal value of lambda with "BFGS" method by minimizing target function. Criteria are either GAIC or GCV value.
#' @noRd
#' @keywords internal
#' @import stats

FindLambda <-
  function(criterion = "GAIC",
           parameter,
           last_lambda = 0,
           min_lambda = 0,
           max_lambda,
           GAIC_kappa = 2,
           trace) {
    if (trace) {
      cat("\n")
      cat("---------------------------------------------------------------------------\n")
      cat(
        "Finding optimal penalization parameter lambda for", parameter,
        "by minimizing", criterion, "\n"
      )
      cat("---------------------------------------------------------------------------\n")
    }
    
    # Set up variables needed for optimization depending on which parameter the lambda is for
    if (parameter == "mu") {
      w <- w_mu
      W <- W_mu
      e <- z_mu
    } else if (parameter == "sigma") {
      w <- w_sigma
      W <- W_sigma
      e <- z_sigma
    }
    # To speed up optimization calculate fixed terms beforehand
    tZW <- tZ %*% W
    tZWZ <- tZW %*% Z
    sqrt_w <- sqrt(w)
    sqrt_w_e <- sqrt_w * e
    n2 <- n ^ 2

    # The minimum lambda of the optimization interval may not be < 0
    min_lambda <-
      max(c(0, min_lambda))
    
    if (trace) {
      cat(
        " Looking for minimum in the interval [",
        sprintf("%.2f", min_lambda), ", ", sprintf("%.2f", max_lambda),
        "]...\n",
        sep = ""
      )
    }
    # Get target function to be minimized: "GAIC" or "GCV" ----
    target <- getTarget(criterion)
    environment(target) <- environment()
    environment(gradient) <- environment()
    # Starting optimization with R optimize function algorithm ----
    while (TRUE) {
      optimization_result <-
        #optimize(target, interval = c(min_lambda, max_lambda))
        optim(last_lambda, target, method = "BFGS", gr = gradient)
      
      #lambda <- optimization_result$minimum # Optimal lambda
      lambda <- optimization_result$par # Optimal lambda
      
      
      # If optimal lambda gets to large through out error:
      if(is.infinite(max_lambda)) {
        stop("Optimal lambda tends to converge against infinity. Optimal value could not be found.")
      }
      
      # If optimal lambda is relatively close to upper bound: extend it (*100)...
      #if ((1 - lambda / max_lambda) < 1e-4) {
      #  max_lambda <- max_lambda * 100
      #  if (trace) {
      #    cat(
      #      " Maximum value for the lambda of ", parameter,
      #      " was not sufficient.\n",
      #      " The upper bound was automatically adjusted to ",
      #      sprintf("%.2f", max_lambda), ".\n",
      #      sep = ""
      #    )
      #  }
      #  # ... and recalculate
      #  next 
      #}
      # Break loop of optimal lambda for mu is found and within bounds
      break
    }
    
    # Store corresponding "GAIC" or "GCV" value 
    #value <- optimization_result$objective
    value <- optimization_result$value
    
    
    if (trace) {
      cat(
        " => Optimal lambda:", sprintf("%.2f", lambda),
        "|", criterion, "=", sprintf("%.2f", value), "\n"
      )
    }
    return(lambda)
  }
