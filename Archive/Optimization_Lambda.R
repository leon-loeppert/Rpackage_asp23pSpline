# Optimization for lambda ----

Optimize_pSpline <- function(Z, y, initial_lambda = 0, method = "asp23pSpline", criterion = "AIC", tolerance = 1e-6, h = 1e-6, maxit = 100, trace = TRUE, ...){

  # Validate input parameters
  if (initial_lambda < 0) {
    stop("Initial lambda must be positive.")
  } else if (initial_lambda > 0) {
    warning("Optimization starting from B-Spline case (initial lambda = 0) is recommended.")
  }
  if (maxit < 1) {
    stop("There must be at least 1 iteration.")
  }
  if (tolerance >= 0.1) {
    message(
      "Warning: It is recommended to use smaller values for \"tolerance\" for the algorithm to converge."
    )
    readline(prompt = "Press [enter] to continue or [esc] to cancel.")
  }
  if (method != "asp23pSpline" & h != 1e-6) {
    warning(
      "The \"h\" argument is only implemented in the \"asp23pSpline\" method and therefore is ignored here."
    )
  }
  if (h >= 0.1) {
    message(
      "Warning: It is recommended to use smaller values for \"h\" to get reasonable approximations of the differentials."
    )
    readline(prompt = "Press [enter] to continue or [esc] to cancel.")
  }
  
  # Initialize lambda (parameter to optimize)
  lambda <- initial_lambda
  
  attrZ <- attributes(Z)
  d <- attrZ$number_basis_functions
  K <- PenaltyMatrix(d, 2)
  n <- attrZ$n
  tZ <- t(Z)
  tZZ <- crossprod(Z)
  
  
  optim_params <-
    list(d = d,
         K = K, 
         n = n, 
         tZ = tZ,
         tZZ = tZZ)
    
  # Define target functions
  target <- switch(
    criterion,
    MSE = function(lambda) {
      PLS_Z <- CreatePenalizedBasis(Z, y, lambda, optimization = TRUE, optim_params)
      f_hat <- PredictSpline(weighted_penalized_Z = PLS_Z, optimization = TRUE)
      
      S <-
        Z %*% inverse(tZZ + (lambda * K)) %*% tZ # p. 469 - Smoother Matrix
      trS <- sum(diag(S))
      
      MSE <- 1 / n * sum(((y - f_hat) / (1 - trS / n)) ^ 2)
      
      return(MSE)
    },
    AIC = function(lambda) {
      PLS_Z <- CreatePenalizedBasis(Z, y, lambda, optimization = TRUE, optim_params)
      f_hat <- PredictSpline(weighted_penalized_Z = PLS_Z, optimization = TRUE)
      
      S <- Z %*% inverse(tZZ + (lambda * K)) %*% tZ # p. 469 - Smoother Matrix
      trS <- sum(diag(S))
      
      sigma_sq_hat <- sum((y - f_hat) ^ 2) / n
      AIC <- n * log(sigma_sq_hat) + 2 * (trS + 1)
      return(AIC)
    },
    stop("Criterion must be one of 'AIC' or 'MSE'.")
  )
  
  # Our own optimization algorithm (Quasi-Newton approach)
  if (method == "asp23pSpline") {
    approx_fd <- function(fun, lambda) {
      result <- (fun(lambda + h) - fun(lambda)) / h
      return(result)
    }
    
    approx_sd <- function(fun, lambda) {
      result <-
        (fun(lambda + h) - 2 * fun(lambda) + fun(lambda - h)) / (h ^ 2)
      return(result)
    }
    
    optimizer <- function(fun, lambda = initial_labda) {
      i <- 0
      delta <- tolerance + 1
      lambda <- initial_lambda
      fd <- approx_fd(fun, lambda)
      fail_counter <- 0
      if(trace) {cat("Iteration", i, ": initial lambda =", lambda, "\n")}
      
      while(delta > tolerance & i < maxit) {
        i <- i + 1
        lambda <-
          lambda - fd / approx_sd(fun, lambda)
        fd <- approx_fd(fun, lambda)
        delta <- abs(fd)
        if((i == 1 | (i %% 2) == 0) & trace) {
          cat(paste("Iteration", i, ": lambda =", lambda, "\n"))
        }
        if ((lambda < 0 & initial_lambda != 0)) {
          if(initial_lambda < 0 & trace) {
            if(((i %% 2) != 0) & trace) {
              cat(paste("Iteration", i, ": lambda =", lambda, "\n"))
            }
            message(
              "Warning: Invalid results. Setting initial lambda to 0 (recommended) and restarting algorithm..."
            )
            fail_counter <- fail_counter + 1
            if(fail_counter >= 2){
              if((i %% 2) != 0) {
                cat(paste("Iteration", i, ": lambda =", lambda, "\n"))
              }
              stop("Optimization failed. Try playing around with different settings for input parameters \"h\" and \"tolerance\".")
            }
            lambda <- 0
            i <- 0
            delta <- tolerance + 1
            fd <- approx_fd(fun, lambda)
          }
        } else if(lambda < 0 & initial_lambda == 0 | lambda == Inf){
          if((i %% 2) != 0) {
            cat(paste("Iteration", i, ": lambda =", lambda, "\n"))
          }
          message("Error: Optimization failed. Try playing around with different settings for input parameters \"h\" and \"tolerance\".")
          stop("Try restarting with \"BFGS\" method.")
          
          #@ vllt hier implementieren
            
        }
      }
      
      PLS_Z <- CreatePenalizedBasis(Z, y, lambda)
      f_hat <- PredictSpline(weighted_penalized_Z = PLS_Z)
      
      results <-
        list(
          "algorithm" = list(
            "criterion" = criterion,
            "method" = method,
            "iterations" = i
          ),
         "spline" = list(
             "PLS_Z" = PLS_Z,
             "f_hat" = f_hat
           ), 
          "lambda" = lambda,
          "value" = fun(lambda)
        )
      return(results)
    }
    
  # Optimization algorithms from the optim() function
  } else if (method %in% c("Nelder-Mead", "BFGS", "CG", "L-BFGS-B", "SANN", "Brent")) {
    
    optimizer <- function(target) {
      optim_result <- optim(par = lambda, fn = target, method = method, 
                            control=list(maxit = maxit, trace=trace), ...)
      
      lambda <- optim_result$par
      PLS_Z <- CreatePenalizedBasis(Z, y, lambda)
      f_hat <- PredictSpline(weighted_penalized_Z = PLS_Z)
      
      results <-
        list(
          "algorithm" = list(
            "criterion" = criterion,
            "method" = method,
            "iterations" = as.numeric(optim_result$counts['gradient'])),
          "spline" = list(
            "PLS_Z" = PLS_Z,
            "f_hat" = f_hat
          ),
          "lambda" = lambda,
          "value" = optim_result$value
        )
      return(results)
    }
    
  } else {
    stop("Optimization method must be one of c(\"asp23pSpline\", \"Nelder-Mead\", 
         \"BFGS\", \"CG\", \"L-BFGS-B\", \"SANN\", \"Brent\").")
  }
  
  result <- optimizer(target)
  
  # Console output
  if(trace){
    if(is.na(result$algorithm$iterations)){
      cat(paste0("The optimal lambda is ", round(result$lambda, 4), " and corresponds to ", 
                 ifelse(criterion == "AIC", "an ", "a "), criterion, " of ", round(result$value, 4), ".\n"))
    } else if (as.numeric(result$algorithm$iterations) < maxit) {
      cat(paste0("The optimal lambda is ", round(result$lambda, 4), " and corresponds to ", 
                 ifelse(criterion == "AIC", "an ", "a "), criterion, " of ", round(result$value, 4), ".\n", 
                 "The optimization took ", result$algorithm$iterations, 
                 " iterations to converge.\n"))
    } else {
      cat(paste0("The lambda obtained after the maximum of ", result$algorithm$iterations, 
                 " iterations is ", round(result$lambda, 4), " and corresponds to ", 
                 ifelse(criterion == "AIC", "an ", "a "), criterion, " of ", round(result$value, 4), ".\n"))
      warning("The maximum number of iterations was not sufficient for the algorithm to converge. Consider increasing \"maxit\".")
    } 
  }
  return(result)
}

