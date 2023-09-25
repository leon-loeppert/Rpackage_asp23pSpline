###############################
# B-Estimation Function
# Input for EstimateSplines()
###############################

#' EstimateBSpline
#' 
#' @description Estimation function for estimating B-Splines. 
#' Includes outer iterations + composing of output element
#' Based on algorithm implemented in the 'lmls' package by Hannes Riebl 
#' + adjustment for iteratively reweighted least squares
#' Updating parameters with Fisher Scoring and WLS
#' @noRd
#' @keywords internal
#' @import lmls
#' @import stats

EstimateBSpline <- 
  function(
    x, y, 
    knots, degree,
    quantile_based,
    init_method, 
    outer_tol,
    maxit_outer,
    trace,
    knot_reduction,
    ...) {
    
    list2env(list(...), envir = environment())
    
    # Check for negative degrees of freedom
    d <- knots + degree - 1
    df <- 2 * d
    df_residual <- n - df
    if (df_residual <= 0) {
      stop("Negative degrees of freedom. You are estimating more parameters than you have observations. Try to reduce knots.")
    }

    # Calculate basis matrix based on knots and degree
    Z <-
      CreateBasis(
        z = x,
        a = min(x),
        b = max(x),
        m = knots,
        l = degree,
        quantile_based = quantile_based
      )
    
    # Unpack and calculate constants
    attrZ <- attributes(Z)
    
    # Initialize sigma and mu depending on chosen method
    init_results <- 
      InitializeOptim(
        Z, y, 
        penalized = FALSE,
        init_method = init_method, 
        trace = trace,
        x = x,
        d = d,
        n = n,
        ...
        ) 
    list2env(init_results, envir = environment()) # returns  mu, sigma, K, tZ, n
  
    # Start optimization algorithm (Fisher Scoring with WLS) ----
    
      # Initialize parameters
      i <- 1
      psi <- 1
      miny <- min(y)
      maxy <- max(y)
      
      # Initialize trace
      if (trace) {
        cat(
          "==============================================================\n",
          "           - B-Spline optimization algorithm -\n",
          "==============================================================\n",
          "Initialization: \"", init_method, "\"",
          "\nMethod: \"Fisher Scoring with WLS\"",
          "\nUsing ", d, " basis functions of degree ", degree,
          " based on ", knots, " knots. \n",
          "--------------------------------------------------------------\n",
          sep = ""
        )
      }
    
      # Calculate outer LLH and GD: 
      LLH_outer_old <- LogLikelihood(y, mu, sigma)
      global_deviance_outer_old <- -2 * LLH_outer_old 
    
      # Starting optimization loop ----
      while (TRUE) { # Loop breaks when global deviance between runs converges
        if(i == 1 & trace) {
          cat("Starting global deviance =",
              sprintf("%.2f", global_deviance_outer_old), 
              "\n--------------------------------------------------------------"
          )
        }
        if (trace) {
          cat("\nIteration ", i, ":",
              "\n Updating gamma and sigma",
              sep = "")
        }
        
        # Update sigma with Fisher Scoring ----
          # Calculate score for log sigma
        u_sigma <- LogSigmaScore(y, mu, sigma)
        
          # Calculate weights and weight matrix for sigma
        w_sigma <- u_sigma ^ 2
        W_sigma <- diag(c(w_sigma))
          # Calculate working variable via Fisher Scoring
        z_sigma <- log(sigma) + 1/u_sigma 
          # Update gamma and sigma via WLS including new weight matrix + backfitting
        tZW_sigma <- tZ %*% W_sigma
        gamma <-
          chol2inv(chol(tZW_sigma %*% Z)) %*% tZW_sigma %*% z_sigma
        sigma <- psi * exp(Z %*% gamma) + (1 - psi) * sigma

        # Calculate global deviance
        global_deviance_new <- -2 * LogLikelihood(y, mu, sigma)

        if (trace) {
          global_deviance_chg <- global_deviance_new - global_deviance_outer_old
          formatted_gd <- sprintf("%.2f", global_deviance_new)
          formatted_chg <- sprintf("%.2f", global_deviance_chg)
          
          cat(" | Global deviance: ", formatted_gd,
              " (", formatted_chg, ")\n",
              sep = ""
          )
        }
        #  Check for plausibility of global deviance ---
          # When global deviance shoots up, there might be a numerical error (e.g., singularity)
          # Algorithm stops such that EstimateSplines() reduces number of knots automatically.
        if(is.nan(global_deviance_new) | (abs(global_deviance_new) > abs(global_deviance_outer_old * 1.5))
        ) {
          if(trace) {
            cat("Convergence problems. Global deviance is shooting up after sigma optimization.\n")
            cat("--------------------------------------------------------------\n")
          }
          if(knot_reduction) {
            stop("Having problems to converge. Global deviance or sigma shooting up after updating sigma. Please reduce number of knots.") 
          }
        }
        global_deviance_old <- global_deviance_new
        
        
        # Update mu with new weights ----
        if (trace) {
          cat(" Updating beta and mu    ")
        }
        
          # Calculate weights for mu
        W_mu <- diag(1/c(sigma^2))
        
          # Update beta and mu via WLS and new weights
        tZW_mu <- tZ %*% W_mu
        beta <-
          chol2inv(chol(tZW_mu %*% Z)) %*% tZW_mu %*% y
        mu <- psi * (Z %*% beta) + (1 - psi) * mu
        
        # Calculate global deviance ---
        global_deviance_new <- -2 * LogLikelihood(y, mu, sigma)
        
        if (trace) {
          global_deviance_chg <- global_deviance_new - global_deviance_old
          formatted_gd <- sprintf("%.2f", global_deviance_new)
          formatted_chg <- sprintf("%.2f", global_deviance_chg)
          
          cat(" | Global deviance: ", formatted_gd,
              " (", formatted_chg, ")\n",
              sep = ""
          )
        }
        #  Check for plausibility of global deviance ----
        if(is.nan(global_deviance_new) | (abs(global_deviance_new) > abs(global_deviance_old * 1.5))
        ) {
          if(trace) {
            cat("Convergence problems. Global deviance is updating after updating location parameters.\n")
            cat("--------------------------------------------------------------\n")
          }
          if(knot_reduction) {
            stop("Having problems to converge. Global deviance shooting up after updating mu. Please reduce number of knots.") 
          }
        }

        # Check for convergence after updating mu and sigma (outer iteration) ----
        if (isTRUE(all.equal(global_deviance_new, global_deviance_outer_old, tol = outer_tol))) {
          converged <- TRUE
          break # If converged, break loop
        }
        if (i == maxit_outer) {
          if (trace) {
            cat(
              "--------------------------------------------------------------",
              "\nMaximum number of iterations reached. No convergence.",
              "\nFinal global deviance:", sprintf("%.4f", global_deviance_new),
              "\n==============================================================\n"
              )
          }
          converged <- FALSE
          break # If maximum number of iterations reached, break loop
        }
        
        if (trace) {
          cat(
            "--------------------------------------------------------------"
          )
        }
        # Lower learning rate; maximum 100 times
        if (i < 101) {
          psi <- psi / 1.02
        }
        
        global_deviance_outer_old <- global_deviance_new
        i <- i + 1
      }
      
      # Check for plausiblity of sigma:
        # Sometimes sigma values shoot up without a significant change in global deviance
        # this happens especially with few observations
        # and leads to wrong estimation; it is recommended to reduce knots then 
      y_range <- maxy - miny
      CI_range <- max(2 * qt(0.975, df_residual) * sigma)
      
      if (CI_range > 2 * y_range) {
        if(trace) {
          cat("Convergence problems. Unreliable values for sigma.\n")
        }
        if(knot_reduction) {
          stop("Having problems to converge. Estimated sigma values are too high. Please reduce number of knots.")
        }
      } else if (trace & converged) {
        cat(
          "--------------------------------------------------------------",
          "\nModel converged after", i, "iterations.",
          "\nFinal global deviance:", sprintf("%.4f", global_deviance_new),
          "\n==============================================================\n"
        )
      }
      
      if(!converged) warning("No convergence after ", maxit_outer, " outer iterations.")
   
      # Calculate weighted basis matrices for location and scale
      weighted_Z_loc <-
        CreateWeightedBasis(Z, beta, parameter = "location")
      weighted_Z_scale <-
        CreateWeightedBasis(Z, gamma, parameter = "scale")
      
      
      # Calculate variance-covariance matrix of estimation coefficients
      W <- diag(1/c(sigma)^2)
      vcov_location <-
        chol2inv(chol(tZ %*% W %*% Z))
      
      vcov_scale <-
        chol2inv(chol(2 * crossprod(Z)))
      
      # Calculating logLik, Global Deviance, AIC, and SBC
      LLH <- LogLikelihood(y, mu, sigma)
      global_deviance <- -2 * LLH
      AIC <- global_deviance + 2 * df
      SBC <- global_deviance + log(n) * df
      
      # Calculate residuals
      residuals <- y - mu
      
      # Save data
      data_output <- 
        list(
          x = x,
          y = y
        )
      attr(data_output, "DGP_parameters") <- attributes(y)$DGP_parameters
    
      # Compose estimation output ----
      output <-
        list(
          data = data_output,
          N = n,
          basis_matrix =
            list(
              Z = Z,
              degree = degree,
              knots = 
                list(
                  m = knots,
                  knots_vec = attrZ$knots_vec,
                  knots_arrangement = attrZ$knots_arrangement
                ),
              number_basis_functions = d
            ),
          weighted_basis =
            list(location = weighted_Z_loc,
                 scale = weighted_Z_scale),
          weights =
            list(location = beta,
                 scale = gamma),
          fitted =
            list(location = mu,
                 scale = sigma),
          residuals = residuals,
          algorithm =
            list(
              type = "(Quasi)-Fisher-Scoring / WLS",
              init_method = init_method,
              estimation_method = "ML",
              iterations = i,
              controls =
                list(
                  outer_tol = outer_tol,
                  maxit_outer = maxit_outer
                ),
              converged = converged
            ),
          goodness_of_fit =
            list(
              global_deviance = global_deviance,
              logLik = LLH,
              AIC = AIC,
              SBC = SBC
            ),
          df =
            list(fit = df,
                 residual = df_residual),
          vcov = 
            list(
              location = vcov_location,
              scale = vcov_scale
            ),
          type = "B-Spline"
        )
      
      # Assign our own "SplineEstimation" class for which we have defined our own methods
      class(output) <- "SplineEstimation"
      
      return(output)
    }
