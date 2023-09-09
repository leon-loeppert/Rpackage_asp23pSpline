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
           penalized,
           init_method,
           trace,
           order_penalty_matrix,
           ...) {
    # Unpack additional arguments
    list2env(list(...), envir = environment())
    # Calculating penalty matrix and other constant input values
    # For avoiding unnecessary double calculations
    if(penalized) {
      K <- PenaltyMatrix(d, order_penalty_matrix)  
    }
    tZ <- t(Z)

    # Initialization for the P-Spline optimization with ...
    if (init_method == "WLS") {
      # ... unpenalized WLS estimation (see Hannes Riebl)
      beta_ols <- solve(crossprod(Z)) %*% tZ %*% y
      mu_ols <- Z %*% beta_ols
      
      s <- log(abs(y - mu_ols)) + 0.635
      gamma <- solve(crossprod(Z)) %*% tZ %*% s
      sigma <- exp(Z %*% gamma)
      W <- diag(1/c(sigma^2))
      
      beta <- solve(tZ %*% W %*% Z) %*% tZ %*% W %*% y
      mu <- Z %*% beta
    } else if (init_method == "OLS") {
      # ... OLS:
      beta <- solve(crossprod(Z)) %*% tZ %*% y
      mu <- Z %*% beta
      residual <- y - mu
      sigma <- matrix(sqrt(crossprod(residual) / (n - d)), nrow = n)
    } else if (init_method == "samplestats") {
      # ... empirical mean and standard deviation:
      mu <- matrix(mean(y), nrow = n)
      sigma <- matrix(sd(y), nrow = n)
    } else if (init_method == "PWLS") {
      # ... penalized WLS estimation (see Hannes Riebl)
      beta_ols <- solve(crossprod(Z)) %*% tZ %*% y
      mu_ols <- Z %*% beta_ols
      
      s <- log(abs(y - mu_ols)) + 0.635
      gamma <- solve(crossprod(Z) + init_lambda_sigma * K) %*% tZ %*% s  
      sigma <- exp(Z %*% gamma)
      W <- diag(1/c(sigma^2))
      
      beta <- solve(tZ %*% W %*% Z + init_lambda_mu * K) %*% tZ %*% W %*% y
      mu <- Z %*% beta
    } else if (init_method == "B") {
      model <-
        EstimateSplines(
          z, 
          y,
          penalized = FALSE,
          init_method = "WLS",
          knots = knots,
          degree = degree,
          quantile_based = quantile_based,
          outer_tol = outer_tol,
          maxit_outer = maxit_outer,
          trace = FALSE
          )
      mu <- model$fitted$location
      sigma <- model$fitted$scale
    }
    
    # Composing initialization output ----
    init_output <-
      list(
        mu = mu,
        sigma = sigma,
        K = 
          if(penalized) 
            {K} else {NULL},
        tZ = tZ,
        n = n
      )
    return(init_output)
  }