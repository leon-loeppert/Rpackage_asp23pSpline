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
  function(x,
           y,
           knots, degree,
           quantile_based,
           init_method,
           outer_tol,
           mu_tol,
           sigma_tol,
           maxit_outer,
           maxit_inner_mu,
           maxit_inner_sigma,
           lambda_criterion,
           init_lambda_mu,
           init_lambda_sigma,
           order_penalty_matrix,
           trace,
           knot_reduction,
           ...
           ) {
    # Unpack additional arguments
    list2env(list(...), envir = environment())
    
    # Calculate basis matrix based on knots and degree; get attributes
    Z <-
      CreateBasis(
        z = x,
        a = min(x),
        b = max(x),
        m = knots,
        l = degree,
        quantile_based = quantile_based
      )
    attrZ <- attributes(Z)
    d <- attrZ$number_basis_functions
    
    # Save copy of y and remove attributes from y to save computation time
    y_copy <- y
    attributes(y) <- NULL

    # Initialize parameters and objects needed in optimization algorithm ( i.e., mu, sigma, K, ...) ----
    # based on different methods
    init_results <-
      InitializeOptim(
        Z,
        y,
        penalized = TRUE,
        init_method,
        trace,
        order_penalty_matrix = order_penalty_matrix,
        init_lambda_mu = init_lambda_mu,
        init_lambda_sigma = init_lambda_sigma,
        knots = knots,
        degree = degree,
        d = d,
        quantile_based = quantile_based,
        outer_tol = outer_tol,
        maxit_outer = maxit_outer,
        n = n,
        x = x
      )
      # Gives out: d, m, mu, sigma, K, tZ, n
    list2env(init_results, envir = environment())

    # Run outer iteration ----
    outer_results <-
      outerP(
        Z, y,
        mu, sigma,
        init_method,
        outer_tol, mu_tol, sigma_tol, 
        maxit_outer, maxit_inner_mu, maxit_inner_sigma,
        lambda_criterion,
        init_lambda_mu, init_lambda_sigma,
        trace,
        knot_reduction,
        tZ = tZ,
        K = K,
        n = n
      )

    list2env(outer_results, envir = environment())
    
    # Creating objects for output list (estimation output) ----
      # Calculate effective degrees of freedom for mu and sigma
      # Mu
    w_mu <- 1 / c(sigma) ^ 2
    W_mu <- diag(w_mu)
    tZW_mu <- tZ %*% W_mu
    S_mu <- Z %*% chol2inv(chol(tZW_mu %*% Z + lambda_mu * K)) %*% tZW_mu
    trS_mu <- sum(diag(S_mu))
      # Sigma
    u_sigma <- LogSigmaScore(y, mu, sigma)
    w_sigma <- u_sigma ^ 2
    W_sigma <- diag(c(w_sigma))
    tZW_sigma <- tZ %*% W_sigma
    S_sigma <-
      Z %*% chol2inv(chol(tZW_sigma %*% Z + lambda_sigma * K)) %*% tZW_sigma
    trS_sigma <- sum(diag(S_sigma))
      # Total
    df_fit <- trS_mu + trS_sigma
    
      # AIC and SBC
    global_deviance_outer_new <- -2 * LogLikelihood(y, mu, sigma)
    AIC <- global_deviance_outer_new + 2 * df_fit
    SBC <- global_deviance_outer_new + log(n) * df_fit
    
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
      chol2inv(chol(tZW_mu %*% Z))
    
    vcov_scale <-
      chol2inv(chol(2 * crossprod(Z)))
    
    # Save output data
    data_output <- 
      list(
        x = x,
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


