################################
# P-Spline estimation function
# Input for EstimateSplines()
################################

#' EstimatePSpline
#' 
#' @description
#' Estimation function for estimating P-Splines. Based on RS-algorithm.
#' @noRd
#' @keywords internal
#' @import lmls
#' @import stats

EstimatePSpline <-
  function(Z,
           y,
           init_method = "lmls",
           estimation_result = NULL,
           outer_tol = 1e-5,
           mu_tol = 1e-5,
           sigma_tol = 1e-5,
           maxit_outer = 20,
           maxit_inner_mu = 1000,
           maxit_inner_sigma = 1000,
           lambda_criterion = "GAIC",
           init_lambda_mu = 0.5,
           init_lambda_sigma = 100,
           trace = TRUE,
           order_penalty_matrix = 2) {
    
    # Save copy of y and remove attributes from y
    y_copy <- y
    attributes(y) <- NULL

    # Initialize parameters and objects needed in optimization algorithm ( i.e., mu, sigma, K, ...) ----
    # based on different methods
    init_results <-
      InitializeOptim(
        Z,
        y,
        spline_type = "P",
        init_method,
        trace = trace,
        estimation_result = estimation_result,
        order_penalty_matrix = order_penalty_matrix
      )
      # Gives out: d, m, lambda_mu = 0, lambda_sigma = 0, sigma, mu, K, tZ, n
    list2env(init_results, envir = environment())
    environment(outer_iteration) <- environment()
    
    # Run outer iteration ----
    outer_results <-
      outer_iteration(
        Z, y,
        init_method,
        outer_tol, mu_tol, sigma_tol, 
        maxit_outer, maxit_inner_mu, maxit_inner_sigma,
        lambda_criterion,
        init_lambda_mu, init_lambda_sigma,
        trace
      )
    
    list2env(outer_results, envir = environment())
    
    # Creating objects for output list (estimation output) ----
    
    # Calculate effective degrees of freedom for mu and sigma
      # Mu
    w_mu <- 1 / c(sigma) ^ 2
    W_mu <- diag(w_mu)
    tZW <- tZ %*% W
    S_mu <- Z %*% solve(tZW %*% Z + lambda_mu * K) %*% tZW
    trS_mu <- sum(diag(S_mu))
      # Sigma
        # passt das???
    u_sigma <- SigmaScore(y, mu, sigma)
    w_sigma <- u_sigma ^ 2
    W_sigma <- diag(c(w_sigma))
    tZW_sigma <- tZ %*% W_sigma
    S_sigma <-
      solve(tZW_sigma %*% Z + lambda_sigma_K) %*% tZW_sigma
    trS_sigma <- sum(diag(S_sigma))
      # Total
    df_fit <- trS_mu + trS_sigma
    
      # AIC and SBC
    global_deviance_outer_new <- -2 * LogLikelihood(y, mu, sigma)
    AIC <- global_deviance_outer_new + 2 * trS_mu
    SBC <- global_deviance_outer_new + log(n) * trS_mu
    
      # Calculate penalized weighted Basis functions
    penweighted_Z_loc <-
      CreateWeightedBasis(Z, beta, parameter = "location", penalized = TRUE)
    penweighted_Z_scale <-
      CreateWeightedBasis(Z, gamma, parameter = "scale", penalized = TRUE)
    
    attr(penweighted_Z_loc, "penalization_parameter") <- lambda_mu
    attr(penweighted_Z_scale, "penalization_parameter") <- lambda_sigma
    
      # Calculate residuals
    residuals <- c(y - mu)
    names(residuals) <- 1:n
    
      # Calculate variance-covariance matrix of estimation coefficients
    vcov_location <-
      solve(tZ %*% W %*% Z)
    
    vcov_scale <-
      solve(2 * crossprod(Z))
    
    # Save output data
    attrZ <- attributes(Z)
    data_output <- 
      list(
        x = attrZ$z,
        y = y_copy
      )
    attr(data_output, "DGP_parameters") <- attributes(y_copy)$DGP_parameters
    
    # Composing output object ----
    output <-
      list(
        data = data_output,
        N = n,
        basis_matrix = list(
          Z = Z,
          degree = attrZ$degree,
          knots = 
            list(
              m = attrZ$knots,
              knots_vec = attrZ$knots_vec,
              knots_arrangement = attrZ$knots_arrangement
            ),
          number_basis_functions = attrZ$number_basis_functions
        ),
        weighted_basis =
          list(location = penweighted_Z_loc,
               scale = penweighted_Z_scale),
        weights =
          list(location = beta,
               scale = gamma),
        fitted =
          list(location = mu,
               scale = sigma),
        residuals = residuals,
        penalization_parameters =
          list(
            location = lambda_mu,
            scale = lambda_sigma,
            penalty_matrix =
              list(K = K,
                   order = order_penalty_matrix)
          ),
        algorithm =
          list(
            type = "Adjusted RS-Algorithm",
            init_method = init_method,
            estimation_method = "ML",
            lambda_criterion = lambda_criterion,
            iterations =
              list(
                outer = outer_i,
                inner_mu_avg = inner_mu_iterations_sum / outer_i,
                inner_sigma_avg = inner_sigma_iterations_sum / outer_i
              ),
            controls =
              list(
                outer_tol = outer_tol,
                mu_tol = mu_tol,
                sigma_tol = sigma_tol,
                maxit_outer = maxit_outer,
                maxit_inner_mu = maxit_inner_mu,
                maxit_inner_sigma = maxit_inner_sigma,
                init_lambda_mu = init_lambda_mu,
                init_lambda_sigma = init_lambda_sigma
              ),
            converged = converged
          ),
        goodness_of_fit = list(
          global_deviance = global_deviance_outer_new,
          logLik = global_deviance_outer_new / -2,
          AIC = AIC,
          SBC = SBC
        ),
        effective_df =
          list(fit = df_fit,
               residual = n - df_fit),
        vcov =
          list(location = vcov_location,
               scale = vcov_scale),
        type = "P-Spline"
      )
    
    # Assign our own "SplineEstimation" class for which we have defined our own methods
    class(output) <- "SplineEstimation"
    
    return(output)
    
  }


