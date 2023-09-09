####################################
# Initialize P-Spline optimization
# Input for outer iteration
####################################

#' InitializeOptim
#'
#' Initializes the P-Spline optimization algorithm with initial values. The output is based on the choosen "input_method".
#' @import stats
#' @noRd
#' @keywords internal
InitializeOptim <-
  function(Z,
           y,
           init_method = "lmls",
           trace = trace,
           estimation_result = NULL,
           order_penalty_matrix = 2) {
  
    # Calculating penalty matrix and other constant input values
    # For avoiding unnecessary double calculations
    attrZ <- attributes(Z)
    m <- attrZ$knots
    d <- attrZ$number_basis_functions
    K <- PenaltyMatrix(d, order_penalty_matrix)
    tZ <- t(Z)
    n <- nrow(Z)
    
    # Initialization for the P-Spline optimization with ...
    if (init_method == "lmls") {
      # ... unpenalized lmls-estimation (B-Spline):
      modelB <- EstimateBSpline(Z, y)
      
      mu <- modelB$fitted$location
      sigma <- modelB$fitted$scale
      
    } else if (init_method == "ols") {
      # ... OLS:
      beta <- solve(crossprod(Z)) %*% tZ %*% y
      mu <- Z %*% beta
      residual <- y - mu
      
      sigma <- matrix(sqrt(crossprod(residual) / (n - d)), nrow = n)
      
    } else if (init_method == "sample_statistics") {
      # ... empirical mean and standard deviation:
      mu <- matrix(mean(y), nrow = n)
      sigma <- matrix(sd(y), nrow = n)
    } else if (init_method == "estimation_result") {
      # ... previous estimation_result 
      # (e.g., B-Spline estimation)
      # used to speed up Code in Simulation Study
      mu <- estimation_result$fitted$location
      sigma <- estimation_result$fitted$scale
    } else if (init_method == "wls") {
      beta_ols <- solve(crossprod(Z)) %*% tZ %*% y
      mu_ols <- Z %*% beta
      
      s <- log(abs(y - mu)) + 0.635
      gamma <- solve(crossprod(Z)) %*% tZ %*% s
      sigma <- exp(s)
      W <- diag(1/c(sigma^2))
      
      beta <- solve(tZ %*% W %*% Z) %*% tZ %*% W %*% y
      mu <- Z %*% beta
    }
    
    # Composing initialization output ----
    init_output <-
      list(
        d = d,
        m = m,
        sigma = sigma,
        mu = mu,
        K = K,
        tZ = tZ,
        n = n
      )
    return(init_output)
  }