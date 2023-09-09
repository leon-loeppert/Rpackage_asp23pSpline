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
           init_lambda = 0,
           GAIC_kappa = 2,
           trace,
           ...
           ) {
    if (trace) {
      cat("\n")
      cat("---------------------------------------------------------------------------\n")
      cat(
        "Finding optimal penalization parameter lambda for", parameter,
        "by minimizing", criterion, "\n"
      )
      cat("---------------------------------------------------------------------------\n")
    }
    # Unpack additional arguments
    list2env(list(...), envir = environment())

    # To speed up optimization calculate fixed terms beforehand
    tZW <- tZ %*% W
    tZWZ <- tZW %*% Z
    sqrt_w <- sqrt(w)
    sqrt_w_e <- sqrt_w * e
    n2 <- n ^ 2
    
    if (trace) {
      cat(
        " Initializing optimizer with lambda = ",
        sprintf("%.2f", init_lambda), "...\n",
        sep = ""
      )
    }
    # Get target function to be minimized: "GAIC" or "GCV" ----
    target <- getTarget(criterion)
    environment(target) <- environment()

    # Starting optimization with R optimize function algorithm ----
      optimization_result <-
        optim(init_lambda, target, method = "BFGS")
      
      lambda <- optimization_result$par # Optimal lambda
  
      # If optimal lambda gets too large or small throw out error:
      if(is.infinite(lambda)) {
        if(trace) {
          cat(" Convergence problems. Reducing number of knots by 1. Restarting.\n")
          cat("---------------------------------------------------------------------------\n")
        }
        stop("Optimal lambda is not finite. Invalid results.")
      }
      
    # Store corresponding "GAIC" or "GCV" value 
    value <- optimization_result$value
    
    if (trace) {
      cat(
        " => Optimal lambda:", sprintf("%.2f", lambda),
        "|", criterion, "=", sprintf("%.2f", value), "\n"
      )
    }
    return(lambda)
  }
