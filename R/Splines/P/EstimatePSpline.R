################################
# P-Spline estimation function
# Input for EstimateSplines()
################################

source("./R/Splines/P/InitializeOptim.R")
source("./R/Splines/P/Outer.R")
source("./R/Splines/P/InnerMu.R")
source("./R/Splines/P/InnerSigma.R")
source("./R/Splines/P/FindLambda.R")
source("./R/Splines/P/Helper_Functions_pOptimization.R")

EstimatePSpline <-
  function(Z,
           y,
           init_method,
           estimation_result = NULL,
           outer_tol,
           mu_tol,
           sigma_tol,
           maxit_outer,
           maxit_inner_mu,
           maxit_inner_sigma,
           lambda_criterion,
           max_lambda_mu,
           max_lambda_sigma,
           lambda_optim_step,
           trace = TRUE,
           order_penalty_matrix = 2) {
    
    start_time <- Sys.time()

    # Initialize parameters and objects needed in optimization algorithm ( i.e., mu, sigma, K, ...) ----
    # based on different methods
    init_results <-
      InitializeOptim(
        Z,
        y,
        init_method,
        trace = trace,
        estimation_result = estimation_result,
        order_penalty_matrix = order_penalty_matrix
      )
      # Gives out: d, m, lambda_mu = 0, lambda_sigma = 0, sigma, mu, K, tZ, n
    list2env(init_results, env = environment())
    environment(outer_iteration) <- environment()
    
    # Run outer iteration ----
    outer_results <-
      outer_iteration(
        Z, y,
        init_method,
        outer_tol, mu_tol, sigma_tol, 
        maxit_outer, maxit_inner_mu, maxit_inner_sigma,
        lambda_criterion,
        max_lambda_mu, max_lambda_sigma, lambda_optim_step,
        trace
      )
    
    list2env(outer_results, envir = environment())
    
    # If desired, inform the user about finishing optimization
    if (trace) {
      time_elapsed <- Sys.time() - start_time
      cat("Optimization algorithm finished after", outer_i, "outer iterations.\n")
      cat("------------------------------------------------------------------------\n")
      
      if (units(time_elapsed) == "secs") {
        cat("Time elapsed: [", sprintf("%.2f", time_elapsed), "s]\n", 
            sep = ""
            )
      } else if (units(time_elapsed == "mins")) {
        time_elapsed_secs <- 
          sprintf("%.f", (as.numeric((time_elapsed)) %% 1) * 100)
        cat(
          "Time elapsed: [", sprintf("%.f", time_elapsed), "m ", 
          time_elapsed_secs, "s]\n",
          sep = ""
        )
      }
    }
    
    # Creating objects for output list (estimation output) ----
    
      # Calculate effective degrees of freedom (for mu) 
    w <- 1 / c(sigma) ^ 2
    W <- diag(w)
    tZW <- tZ %*% W
    S_mu <- Z %*% solve(tZW %*% Z + lambda_mu * K) %*% tZW
    trS_mu <- sum(diag(S_mu))
    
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
      solve(t(Z) %*% W %*% Z)
    
    vcov_scale <-
      solve(2 * crossprod(Z))
    
    # Composing output object ----
    attrZ <- attributes(Z)
    output <-
      list(
        data =
          list(z = attrZ$z,
               y = y),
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
                init_max_lambda_mu = max_lambda_mu,
                init_max_lambda_sigma = max_lambda_sigma,
                lambda_optim_step = lambda_optim_step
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
          list(fit = trS_mu,
               residual = n - trS_mu),
        vcov =
          list(location = vcov_location,
               scale = vcov_scale),
        type = "P-Spline"
      )
    
    # Assign our own "SplineEstimation" class for which we have defined our own methods
    class(output) <- "SplineEstimation"
    
    return(output)
    
  }


