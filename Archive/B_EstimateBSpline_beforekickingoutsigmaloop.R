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

EstimateBSpline <- function(Z, y, 
                            init_method, 
                            outer_tol,
                            sigma_tol,
                            maxit_outer,
                            maxit_inner_sigma,
                            trace,
                            ...) {
  # Unpack additional arguments
  list2env(list(...), envir = environment())
  # Initialize sigma and mu depending on chosen method
  init_results <- InitializeOptim(Z, y, spline_type = "B", init_method = "wls", trace = trace) 
  list2env(init_results, envir = environment())

  # Start optimization algorithm
  outer_results <-
    outerB(Z,
           y,
           mu,
           sigma,
           init_method,
           outer_tol,
           sigma_tol,
           maxit_outer,
           maxit_inner_sigma,
           trace = trace, tZ = tZ)
  list2env(outer_results, envir = environment())
  
  # Calculate weighted basis matrices for location and scale
  weighted_Z_loc <-
    CreateWeightedBasis(Z, beta, parameter = "location")
  weighted_Z_scale <-
    CreateWeightedBasis(Z, gamma, parameter = "scale")
  
  
  # Degrees of freedom
  df <- 2 * d
  df_residual <- n - df
  
  # Calculate variance-covariance matrix of estimation coefficients
  W <- diag(1/c(sigma)^2)
  vcov_location <-
    solve(tZ %*% W %*% Z)
  
  vcov_scale <-
    solve(2 * crossprod(Z))
  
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
      x = attributes(Z)$z,
      y = y
    )
  attr(data_output, "DGP_parameters") <- attributes(y)$DGP_parameters

  # Compose estimation output ----
  attrZ <- attributes(Z)
  output <-
    list(
      data = data_output,
      N = n,
      basis_matrix =
        list(
          Z = Z,
          degree = attrZ$degree,
          knots = 
            list(
              m = attrZ$knots,
              knots_vec = attrZ$knots_vec,
              knots_arrangement = attrZ$knots_arrangement#,
              #knots_init = algorithm$knots_init
            ),
          number_basis_functions = attrZ$number_basis_functions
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
          iterations = list(
            outer = outer_i#,
            #inner_sigma_avg = inner_sigma_iterations_sum / outer_i
          ),
          controls =
            list(
              outer_tol = outer_tol,
              sigma_tol = sigma_tol,
              maxit_outer = maxit_outer,
              maxit_inner_sigma = maxit_inner_sigma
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
