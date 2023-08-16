#source("./R/Create_Basis_Functions.R")
#source("./R/Plot_Functions.R")
#source("./R/Helper_Functions.R")
#source("./R/simulate_data.R")
#
#data <- SimulateData(3000)
#plot(data$x, data$y, type = "p")
#z <- data$x 
#a <- min(z) # left border; recommended to set min(z)
#b <- max(z) # right border; recommended to set max(z)
#m <- 40 # number of knots 
#l <- 3 # degree of the Basis Functions
#d <- m + l - 1
#
#Z <- CreateBasis(z, a, b, m, l)
#y <- data$y

# Optimization for lambda ----

optimize_pspline <- function(Z, y, initial_lambda = 0, method = "asp23pSpline", criterion = "AIC", tolerance = 1e-5, h = 1e-5, maxit = 100){
  
  # Validate input parameters
  if (initial_lambda < 0) {
    stop("Initial lambda must be positive.")
  } else if (initial_lambda) {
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
  if (method != "asp23pSpline" & h != 1e-5) {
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
  
  d <- dim(Z)[2]
  D <- diffmatrix(d, 1)
  K <- t(D) %*% D
  n <- dim(Z)[1]
  
  # Define target functions
  target <- switch(
    criterion,
    MSE = function(lambda) {
      PLS_Z <- CreatePenalizedBasis(Z, y, lambda)
      f_hat <- apply(PLS_Z, 1, sum)
      
      S <-
        Z %*% solve((t(Z) %*% Z) + (lambda * K)) %*% t(Z) # p. 469 - Smoother Matrix
      trS <- sum(diag(S))
      
      MSE <- 1 / n * sum(((y - f_hat) / (1 - trS / n)) ^ 2)
      
      return(MSE)
    },
    AIC = function(lambda) {
      PLS_Z <- CreatePenalizedBasis(Z, y, lambda)
      f_hat <- apply(PLS_Z, 1, sum)
      
      S <- Z %*% solve((t(Z) %*% Z) + (lambda * K)) %*% t(Z) # p. 469 - Smoother Matrix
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
      return((fun(lambda + h) - fun(lambda)) / h)
    }
    
    approx_sd <- function(fun, lambda) {
      second_derivative <-
        (fun(lambda + h) - 2 * fun(lambda) + fun(lambda - h)) / (h ^ 2)
      return(second_derivative)
    }
    
    optimizer <- function(fun, lambda = initial_labda) {
      i <- 0
      delta <- tolerance + 1
      lambda <- initial_lambda
      fd <- approx_fd(fun, lambda)
      
      while(delta > tolerance & i < maxit) {
        i <- i + 1
        lambda <-
          lambda - fd / approx_sd(fun, lambda)
        fd <- approx_fd(fun, lambda)
        delta <- abs(fd)
        cat(paste("Iteration", i, ": lambda =", lambda, "\n"))
        if (lambda < 0) {
          message(
            "Warning: Invalid results. Setting initial lambda to 0 (recommended) and restarting algorithm..."
          )
          lambda <- 0
          i <- 0
        }
      }
      
      results <-
        list(
          "algorithm" = list(
            "criterion" = criterion,
            "method" = method,
            "iterations" = i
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
                            control=list(maxit = maxit, abstol = tolerance, trace=TRUE))
      results <-
        list(
          "algorithm" = list(
            "criterion" = criterion,
            "method" = method,
            "iterations" = as.numeric(optim_result$counts['gradient'])
          ),
          "lambda" = optim_result$par,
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
  if (as.numeric(result$algorithm['iterations']) < maxit) {
    cat(paste0("The optimal lambda is ", round(result$lambda, 4), " and corresponds to ", 
               ifelse(criterion == "AIC", "an ", "a "), criterion, " of ", round(result$value, 4), ".\n", 
               "The optimization took ", result$algorithm$iterations, 
               " iterations to converge.\n"))
  } else {
    cat(paste0("The lambda obtained after the maximum of ", result$algorithm$iterations, 
               " iterations is ", round(result$lambda, 4), " and corresponds to ", 
               ifelse(criterion == "AIC", "an ", "a "), criterion, " of ", round(result$value, 4), ".\n"))
    warning("The maximum number of iterations was not sufficient for the algorithm to converge.")
  }
  return(result)
}

# optimize_pspline(Z = Z, y = y, method = "asp23pSpline", criterion = "MSE")

