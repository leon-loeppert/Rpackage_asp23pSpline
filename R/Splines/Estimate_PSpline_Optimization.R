# Estimate P-Spline: ----

# @ add init_method to algorithm

EstimatePSpline <- 
  function(
    Z, y,
    init_method, 
    estimation_result = NULL,
    outer_tol, mu_tol, sigma_tol, 
    maxit_outer, maxit_inner_mu, maxit_inner_sigma,
    lambda_criterion,
    max_lambda_mu, max_lambda_sigma, lambda_optim_step,
    trace = TRUE,
    order_penalty_matrix = 2
    ) {
    start_time <- Sys.time()

    # Initialize parameters based on different methods ----
    init_results <- 
      InitializeOptim(Z, y, init_method, trace = trace, 
                      estimation_result = estimation_result,
                      order_penalty_matrix = order_penalty_matrix)
    list2env(init_results, env = environment()) 
    environment(outer_iteration) <- environment()
    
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
    
    if(trace) {
      time_elapsed <- Sys.time() - start_time
      cat("Optimization algorithm finished after", outer_i, "outer iterations.\n")
      cat("------------------------------------------------------------------------\n") 
      
      if (units(time_elapsed) == "secs") {
        cat("Time elapsed: [", sprintf("%.2f", time_elapsed), "s]\n", sep = "") 
      } else if (units(time_elapsed == "mins")) {
        time_elapsed_secs <- sprintf("%.f", (as.numeric((time_elapsed)) %% 1)*100)
        cat("Time elapsed: [", sprintf("%.f", time_elapsed), "m ", time_elapsed_secs, "s]\n", sep = "") 
      }
    }
    
    # Composing output list: ----
    
      # Calculate effective degrees of freedom (for mu) ----
    w <- 1/c(sigma)^2
    W <- diag(w)
    tZW <- tZ %*% W
    S_mu <- Z %*% solve(tZW %*% Z + lambda_mu * K) %*% tZW
    trS_mu <- sum(diag(S_mu))
    
      # AIC and SBC
    global_deviance_outer_new <- -2 * LogLikelihood(y, mu, sigma)
    AIC <- global_deviance_outer_new + 2 * trS_mu
    SBC <- global_deviance_outer_new + log(n) * trS_mu
    
      # Calculate penalized weighted Basis functions ----
    penweighted_Z_loc <- CreateWeightedBasis(Z, beta, parameter = "location", penalized = TRUE)
    penweighted_Z_scale <- CreateWeightedBasis(Z, gamma, parameter = "scale", penalized = TRUE)
    
      # Calculate residuals ----
    residuals <- c(y - mu)
    names(residuals) <- 1:n
    
      # Calculate variance-covariance matrix of estimation coefficients ----
    vcov_location <-
      solve(t(Z) %*% W %*% Z)
    
    vcov_scale <-
      solve(2 * crossprod(Z))
    
      # Create output object ----
    output <-
      list(
        data = 
          list(
            z = attributes(Z)$z,
            y = y
          ),
        N = n,
        basis_matrix = list(
          Z = Z,
          degree = attributes(Z)$degree,
          knots = attributes(Z)$knots,
          number_basis_functions = attributes(Z)$number_basis_functions
        ),
        weighted_basis =
          list(
            location = penweighted_Z_loc,
            scale = penweighted_Z_scale
          ),
        weights = 
          list(
            location = beta,
            scale = gamma
          ),
        fitted = 
          list(
            location = mu,
            scale = sigma
          ),
        residuals = residuals,
        penalization_parameters = 
          list(
            location = lambda_mu,
            scale = lambda_sigma,
            penalty_matrix =
              list(
                K = K,
                order = order_penalty_matrix
              )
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
                inner_mu_avg = inner_mu_iterations_sum/outer_i,
                inner_sigma_avg = inner_sigma_iterations_sum/outer_i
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
          logLik = global_deviance_outer_new/-2,
          AIC = AIC,
          SBC = SBC
        ), 
        effective_df = 
          list(
            fit = trS_mu,
            residual = n - trS_mu),
        vcov = 
          list(
            location = vcov_location,
            scale = vcov_scale
          ),
        type = "P-Spline"
      ) 
    
    class(output) <- "SplineEstimation"
    
    return(output)
    
  
}
                             


# Outer  iteration: ----

outer_iteration <-
  function(
    Z, y,
    init_method,
    outer_tol, mu_tol, sigma_tol, 
    maxit_outer, maxit_inner_mu, maxit_inner_sigma,
    lambda_criterion,
    max_lambda_mu, max_lambda_sigma, lambda_optim_step,
    trace
    ){
    outer_i <- 1

    inner_mu_iterations_sum <- 0
    inner_sigma_iterations_sum <- 0
    
    min_lambda_mu <- 0
    min_lambda_sigma <- 0
    
    while(TRUE) {
      if(trace) {
        cat("\n")
        cat("==============================================================\n")
        cat("          Starting outer optimization - Iteration", outer_i, "\n")
        cat("==============================================================\n")
      }

      # Calculate outer LLH: ----
      LLH_outer_old <- LogLikelihood(y, mu, sigma)
      global_deviance_outer_old <- -2 * LLH_outer_old
      
      if(trace) {
        cat("\n")
        if(outer_i == 1) {
          attrZ <- attributes(Z)
          d <- attrZ$number_basis_functions
          m <- attrZ$knots
          l <- attrZ$degree
          cat(" Optimization algorithm initialized with", init_method, "results using",
              d, "basis functions of degree", l, "based on", m, "knots.\n")
        }
        cat(" Starting global deviance =", sprintf("%.2f", global_deviance_outer_old), "\n") 
      }
      
      # Inner iteration for mu optimization ----
      environment(InnerMu) <- environment() 
      inner_mu_results <- InnerMu(mu, sigma, lambda_mu, maxit_inner_mu)
      list2env(inner_mu_results, env = environment())
      
      inner_mu_iterations_sum <- inner_mu_iterations_sum + inner_mu_iterations
      
      # Optimize penalization parameter lambda for mu by minimizing GAIC/GCV criterion ----
      environment(FindLambda) <- environment() 
      lambda_mu <- FindLambda(criterion = lambda_criterion, parameter = "mu", 
                              min_lambda = min_lambda_mu, max_lambda = max_lambda_mu, 
                              lambda_optim_step,
                              GAIC_kappa = 2, trace)
      
      lambda_mu_interval <- max(c(lambda_mu * lambda_optim_step), 0.1)

      
      
      max_lambda_mu <- lambda_mu + lambda_mu_interval
      min_lambda_mu <- lambda_mu - lambda_mu_interval
      
      # Update beta and mu with optimal lambda for mu ----
      tZW_mu <- tZ %*% W_mu
      beta <- solve(tZW_mu  %*% Z + (lambda_mu * K)) %*% tZW_mu %*% z_mu
      mu <- Z %*% beta
      global_deviance_penal_mu <- -2 * LogLikelihood(y, mu, sigma)
      if(trace) {
        cat(" Updating beta and mu...\n")
        cat(" Global deviance:", sprintf("%.2f", global_deviance_penal_mu), "\n")
      }
      
      
      # Inner iteration for sigma optimization ----
      environment(InnerSigma) <- environment() 
      inner_sigma_results <- InnerSigma(mu, sigma, lambda_sigma, maxit_inner_sigma)
      list2env(inner_sigma_results, env = environment())
      inner_sigma_iterations_sum <- inner_sigma_iterations_sum + inner_sigma_iterations
      
      # Optimize penalization parameter lambda for sigma by minimizing GAIC/GCV criterion ----
      lambda_sigma <- FindLambda(criterion = lambda_criterion, parameter = "sigma", 
                                 min_lambda = min_lambda_sigma, max_lambda = max_lambda_sigma,
                                 lambda_optim_step,
                                 GAIC_kappa = 2, trace)
      
      lambda_sigma_interval <- lambda_sigma * lambda_optim_step
      max_lambda_sigma <- lambda_sigma + lambda_sigma_interval
      min_lambda_sigma <- lambda_sigma - lambda_sigma_interval
      
      # Update gamma and sigma with optimal lambda ----
      tZW_sigma <- tZ %*% W_sigma
      gamma <- solve(tZW_sigma %*% Z + (lambda_sigma * K)) %*% tZW_sigma %*% z_sigma
      sigma <- exp(Z %*% gamma)
      
      global_deviance_penal_sigma <- -2 * LogLikelihood(y, mu, sigma)
      if(trace) {
        cat(" Updating gamma and sigma...\n")
        cat(paste(" Global deviance:", sprintf("%.2f", global_deviance_penal_sigma), "\n"))
      }
      
      # Check for convergence ----
      LLH_outer_new <- LogLikelihood(y, mu, sigma)
      
      # Calulate global deviance ----
      global_deviance_outer_new <- -2*LLH_outer_new
      
      if(trace) {
        global_deviance_outer_chg <- global_deviance_outer_new - global_deviance_outer_old
        formatted_outer_gd <- sprintf("%.2f", global_deviance_outer_new)
        formatted_outer_chg <- sprintf("%.2f", global_deviance_outer_chg) 
        
        cat("\n")
        cat("---------------------------------------------------------------------------\n")
        cat("Finished outer it.", outer_i, "\nGlobal deviance =", formatted_outer_gd, "| Deviance change:", formatted_outer_chg)
      }
      
      if (all.equal(global_deviance_outer_new, global_deviance_outer_old, tol = outer_tol) == TRUE) {
         if (trace) {
           cat("\nModel converged!\n")
         }
        converged <- TRUE
        break
      } else if (trace) {
        cat(" | Model not converged!\n"
            )
      }
      if(outer_i == maxit_outer) {
        if(trace) {
          cat("Maximum number of outer iterations reached.\n")
        }
        converged <- FALSE
        break
      }
      
      if(trace) {
        cat("---------------------------------------------------------------------------\n")
        cat("\n")
      }
      
      if (outer_i < 5)
      lambda_optim_step <- lambda_optim_step / 2
      outer_i <- outer_i + 1
    }
    
    result <-
      list(
        outer_i = outer_i,
        inner_mu_iterations_sum = inner_mu_iterations_sum,
        inner_sigma_iterations_sum = inner_sigma_iterations_sum,
        global_deviance_outer_new = global_deviance_outer_new,
        beta = beta,
        gamma = gamma,
        mu = mu,
        sigma = sigma,
        lambda_mu = lambda_mu,
        lambda_sigma = lambda_sigma,
        converged = converged
      )
    return(result)
  }


# Defining inner mu optimization function ----
  # Inner optimization of mu; sigma held constant
InnerMu <- 
  function(
    mu, sigma, lambda_mu, maxit_inner_mu
    ) {

    if(trace) {
      cat("\n")
      cat("---------------------------------------------------------------------------\n")
      cat("Starting inner optimization of mu while keeping sigma constant\n")
      cat("---------------------------------------------------------------------------\n")
    }
    
    # Initialize iterator value i and step size phi
    i <- 1
    phi <- 1
    
    # Calculate LLH and global deviance before updating mu
    global_deviance_old <- -2 * LogLikelihood(y, mu, sigma)
    
    while(TRUE) {
  
      # Calculating score for mu
      u_mu <- MuScore(y, mu, sigma)
      
      # Calculate iterative weights and Weight Matrix of mu
      w_mu <- u_mu^2
      W_mu <- diag(c(w_mu))
      
      # Calculate iterative working variable
      z_mu <- mu + 1/u_mu
      
      # Update beta via PWLS Estimation
      tZW_mu <- tZ %*% W_mu
      beta <- solve(tZW_mu %*% Z + lambda_mu * K) %*% tZW_mu %*% z_mu
      
      # Recalculate mu
      mu <- phi * (Z %*% beta) + (1 - phi) * mu
      
      # Check for convergence
      # CaLulate global deviance
      global_deviance_new <- -2 * LogLikelihood(y, mu, sigma)
      
      if(trace) {
        global_deviance_chg <- global_deviance_new - global_deviance_old
        formatted_gd <- sprintf("%.2f", global_deviance_new)
        formatted_chg <- sprintf("%.2f", global_deviance_chg)
      }

      if(trace) {
        cat(" It. ", i, ": Global deviance: ", formatted_gd, " | Deviance change: ", formatted_chg, "\n", sep = "")
      }
      
      if (all.equal(global_deviance_new, global_deviance_old, tol = mu_tol) == TRUE) {
        if(trace){
           cat(" Mu converged!\n", sep = "")  
        }
        break
      }
      
      if(i == maxit_inner_mu) {
        if(trace) {
          cat(" Maximum number of inner iterations reached for mu.")
        }
        break
      }
      
      global_deviance_old <- global_deviance_new
      i <- i + 1
      
      if(i < 6) { # @ only 5 times!
        phi <- phi / 2 
      }
    }

    result <- 
      list(
        mu = mu,
        global_deviance_mu = global_deviance_new,
        z_mu = z_mu,
        w_mu = w_mu,
        W_mu = W_mu,
        inner_mu_iterations = i
      )
    return(result)
  }


# Defining function for finding penalization parameter lambda my minimizing GAIC or GCV criterion: ----
FindLambda <- 
  function(
    criterion = "GAIC", parameter, min_lambda = 0, max_lambda, lambda_optim_step, 
    GAIC_kappa = 2, trace
    ) {
    
    if(trace){
      cat("\n")
      cat("---------------------------------------------------------------------------\n")
      cat("Finding optimal penalization parameter lambda for", parameter, "by minimizing", criterion, "\n")
      cat("---------------------------------------------------------------------------\n") 
    }
    
    if(parameter == "mu") {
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
    n2 <- n^2
    
    min_lambda <- max(c(0, min_lambda)) # may not be smaller than zero!
    
    if(trace) {
      cat(" Looking for minimum in the interval [", sprintf("%.2f", min_lambda), ", ", sprintf("%.2f", max_lambda), "]...\n", sep = "")
    }
    target <- getTarget(criterion)
    environment(target) <- environment() 
    
    while(TRUE){ 
      optimization_result <- #optim(par = lambda_old, fn = target, method = "BFGS")
        optimize(target, interval = c(min_lambda, max_lambda)) # @ Which algorithm does it use? Brent?
      
      lambda <- optimization_result$minimum
      
      if((1 - lambda/max_lambda) < 1e-4) { # lambda reaches upper bound: extend upper bound
        max_lambda <- max_lambda * 10
        if (trace) {
          cat(" Maximum value for the lambda of ", parameter, " was not sufficient.\n", 
          " The upper bound was automatically adjusted to ", sprintf("%.2f", max_lambda), ".\n", sep = "")
        }
        next
      }
      break
    }
    
    
    value <- optimization_result$objective
    
    if(trace) {
      cat(" => Optimal lambda:", sprintf("%.2f", lambda), "|", 
                criterion, "=", sprintf("%.2f", value),  "\n")
    }
    return(lambda)
  }


# Defining inner sigma optimization function ----
  # Inner optimization of sigma; mu held constant
InnerSigma <- 
  function(
    mu, sigma, lambda_sigma, maxit_inner_sigma
    ) {
    
    if(trace) {
      cat("\n")
      cat("---------------------------------------------------------------------------\n")
      cat("Starting inner optimization of sigma while keeping mu constant\n")
      cat("---------------------------------------------------------------------------\n")
    }
    
    # Initialize iterator value i and step size phi
    i <- 1
    phi <- 1
    
    # Calculate LLH and global deviance before updating sigma
    global_deviance_old <- -2 * LogLikelihood(y, mu, sigma)
    
    while(TRUE) {
      
      # Calculate sigma score
      u_sigma <- SigmaScore(y, mu, sigma)
      
      # Calculate sigma iterative weights and W matrix
      w_sigma <- u_sigma^2
      W_sigma <- diag(c(w_sigma))
      
      # Calculate sigma iterative working variable
      z_sigma <- log(sigma) + 1/u_sigma
      
      # Update gamma via PWLS Estimation
      tZW_sigma <- tZ %*% W_sigma
      gamma <- solve(tZW_sigma %*% Z + lambda_sigma * K) %*% tZW_sigma %*% z_sigma
      
      # Recalculate sigma
      sigma <- phi * exp(Z %*% gamma) + (1 - phi) * sigma
      
      # Check for convergence
      # CaLulate global deviance
      global_deviance_new <- -2 * LogLikelihood(y, mu, sigma)
      
      if(trace) {
        global_deviance_chg <- global_deviance_new - global_deviance_old
        formatted_gd <- sprintf("%.2f", global_deviance_new)
        formatted_chg <- sprintf("%.2f", global_deviance_chg) 
      }
      
      if (all.equal(global_deviance_new, global_deviance_old, tol = mu_tol) == TRUE) {
        if(trace) {
          cat(" It. ", i, ": Global deviance: ", formatted_gd, " | Deviance change: ", formatted_chg, "\n Sigma converged!\n", sep = "")
        }
        break
      } else if(trace) {
        cat(" It. ", i, ": Global deviance: ", formatted_gd, " | Deviance change: ", formatted_chg, "\n", sep = "")
      }
      
      if(i == maxit_inner_sigma) {
        if(trace) {
          cat(" Maximum number of inner iterations reached for sigma.")
        }
        break
      }
      
      global_deviance_old <- global_deviance_new
      
      if(i < 6) { # @ only 5 times!
        phi <- phi / 2 
      }
      i <- i + 1
    }
    
    result <- 
      list(
        sigma = sigma,
        global_deviance_sigma = global_deviance_new,
        z_sigma = z_sigma,
        w_sigma = w_sigma,
        W_sigma = W_sigma,
        inner_sigma_iterations = i
      )
    return(result)
  }


# Defining function for initialization of P-Spline optimization algorithm: ----
InitializeOptim <- 
  function(
    Z, y, init_method = "lmls", trace = trace, 
    estimation_result = NULL,
    order_penalty_matrix = 2
    ) {

    # Initialize lambdas 
    lambda_mu <- 0
    lambda_sigma <- 0
    
    n <- nrow(Z)
    d <- attributes(Z)$number_basis_functions
    
    # For avoiding unnecessary double calculations
    tZ <- t(Z)
    
    if(init_method == "lmls") {
      # Initialization with parameters from unpenalized lmls estimation (B-Spline):
      B_estimation <- EstimateBSpline(Z, y)
      
      mu <- B_estimation$fitted$location
      sigma <- B_estimation$fitted$scale
      
    } else if(init_method == "ols") {
      # Initialize with OLS:
      beta <- solve(crossprod(Z)) %*% tZ %*% y
      residual <- y - Z %*% beta
      
      mu <- Z %*% beta
      sigma <- matrix(sqrt(crossprod(residual)/(n-d)), nrow = n)
      
    } else if(init_method == "sample_statistics"){
      # Initialize with empirical mean and standard deviation
      mu <- matrix(mean(y), nrow = n)
      sigma <- matrix(sd(y), nrow = n)
    } else if(init_method == "estimation_result") {
      mu <- estimation_result$fitted$location
      sigma <- estimation_result$fitted$scale
    }
    
    # Calculating penalty matrix and other constant input values
    attrZ <- attributes(Z)
    m <- attrZ$knots
    d <- attrZ$number_basis_functions
    n <- attrZ$n
    K <- PenaltyMatrix(d, order_penalty_matrix)
    
    # Composing initialization output
    params <- 
      list(
        Z = Z,
        d = d,
        m = m,
        lambda_mu = lambda_mu,
        lambda_sigma = lambda_sigma,
        sigma = sigma,
        mu = mu,
        K = K,
        tZ = tZ,
        n = n)
    
    return(params)
  }



 #Try out ----
#p_estimation_new <- 
#  EstimatePSpline(
#    Z, y,
#    init_method = "lmls", 
#    outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-5, 
#    maxit_outer = 20, maxit_inner_mu = 20, maxit_inner_sigma = 100,
#    lambda_criterion = "GAIC",
#    max_lambda_mu = 100, max_lambda_sigma = 1e5, 
#    lambda_optim_step = 0.2,
#    trace = TRUE
#  )
#
#microbenchmark(
#  EstimatePSpline(
#    Z, y,
#    init_method = "lmls", 
#    outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-5, 
#    maxit_outer = 20, maxit_inner_mu = 20, maxit_inner_sigma = 100,
#    lambda_criterion = "GAIC",
#    max_lambda_mu = 100, max_lambda_sigma = 1e5, 
#    lambda_optim_step = 0.2,
#    trace = TRUE
#  ), 
#  times = 1
#)


# Finding optimal default parameters ----
#library(microbenchmark)
#microbenchmark(
#  outer_iteration(outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-5,
#                  maxit_outer = 50, maxit_inner_sigma = 10, maxit_inner_mu = 10), # 3.
#  outer_iteration(outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-12,
#                  maxit_outer = 50, maxit_inner_sigma = 10, maxit_inner_mu = 10), # 2.
#  outer_iteration(outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-5,
#                  maxit_outer = 10, maxit_inner_sigma = 80, maxit_inner_mu = 10), # 1.
#  outer_iteration(outer_tol = 1e-5, mu_tol = 1e-12, sigma_tol = 1e-12,
#                  maxit_outer = 10, maxit_inner_sigma = 80, maxit_inner_mu = 10), # 4. (mit abstand)
#  times = 1
#)

#microbenchmark(outer_iteration(init_method = "lmls", 
#                               outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-5, 
#                               maxit_outer = 20, maxit_inner_mu = 20, maxit_inner_sigma = 100),
#               outer_iteration(init_method = "ols", 
#                               outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-5, 
#                               maxit_outer = 20, maxit_inner_mu = 20, maxit_inner_sigma = 100),
#               outer_iteration(init_method = "sample_statistics", 
#                               outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-5, 
#                               maxit_outer = 20, maxit_inner_mu = 20, maxit_inner_sigma = 100),
#               times = 2
#               )





# @aktiviere und deaktiviere trace


# Compare results with GAMLSS package: ----
#mu <- P_estimation$fitted$location
#sigma <- P_estimation$fitted$scale
#
#library(gamlss)
#
#gamlss_model <- gamlss(formula = y ~ pb(z) -1, sigma.formula = y ~ pb(z) - 1)
#
#gamlss_mu <- fv(gamlss_model, "mu")
#gamlss_sigma <- fv(gamlss_model, "sigma")
#plot(z, y, col = "lightgrey")
#lines(z, gamlss_mu, type = "line", col = "green")
#lines(z, gamlss_mu + 1.96*gamlss_sigma, col = "green", lty = "dotted")
#lines(z, gamlss_mu - 1.96*gamlss_sigma, col = "green", lty = "dotted")
#
#lines(z, mu, col = "red")
#lines(z, mu + 1.96*sigma, lty = "dotted", col = "red")
#lines(z, mu - 1.96*sigma, lty = "dotted", col = "red")
#
#gamlss_model$G.deviance




# Also compare sigma with real function: ----
#mysigmadf <- GenerateData(x = z, param_list = attributes(data)$DGP_parameters, dgp_sd_only = TRUE)
#
#
#
#plot(z, P_estimation$fitted$scale)
#lines(mysigmadf$x, mysigmadf$y, col = "green" )


