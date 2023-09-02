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
    
    # Initialize lambdas with 0 (unpenalized)
    lambda_mu <- 0
    lambda_sigma <- 0
    
    # Calculating penalty matrix and other constant input values
    # For avoiding unnecessary double calculations
    attrZ <- attributes(Z)
    m <- attrZ$knots
    d <- attrZ$number_basis_functions
    n <- attrZ$n
    K <- PenaltyMatrix(d, order_penalty_matrix)
    tZ <- t(Z)
    n <- nrow(Z)
    
    # Initialization for the P-Spline optimization with ...
    if (init_method == "lmls") {
      # ... unpenalized lmls-estimation (B-Spline):
      B_estimation <- EstimateBSpline(Z, y)
      
      mu <- B_estimation$fitted$location
      sigma <- B_estimation$fitted$scale
      
    } else if (init_method == "ols") {
      # ... OLS:
      beta <- solve(crossprod(Z)) %*% tZ %*% y
      residual <- y - Z %*% beta
      
      mu <- Z %*% beta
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
    }
    
    # Composing initialization output ----
    init_output <-
      list(
        d = d,
        m = m,
        lambda_mu = lambda_mu,
        lambda_sigma = lambda_sigma,
        sigma = sigma,
        mu = mu,
        K = K,
        tZ = tZ,
        n = n
      )
    return(init_output)
  }