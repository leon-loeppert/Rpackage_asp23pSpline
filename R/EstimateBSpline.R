###############################
# B-Estimation Function
# Input for EstimateSplines()
###############################

#' EstimateBSpline
#' 
#' @description Estimation function for estimating B-Splines. Based on "lmls"-package algorithm.
#' @noRd
#' @keywords internal
#' @import lmls
#' @import stats

EstimateBSpline <- function(Z, y) {
  # Estimate B-Spline with lmls-package ----
  regdata <- data.frame(y = y, Z = Z)
  scale_formula <-
    as.formula(paste("~", paste(colnames(regdata)[-1], collapse = "+"), "-1"))

  modelB <- 
    lmls(location = y ~ . - 1,
         scale = scale_formula,
         data = regdata)
  # Calculate weighted basis matrices for location and scale
  weights <- modelB$coefficients
  weighted_Z_loc <-
    CreateWeightedBasis(Z, weights$location, parameter = "location")
  weighted_Z_scale <-
    CreateWeightedBasis(Z, weights$scale, parameter = "scale")
  
  # Calculate mu and sigma
  fit <- modelB$fitted.values
  attributes(fit$location)$DGP_parameters <- NULL
  attributes(fit$scale)$DGP_parameters <- NULL
  mu <- fit$location
  sigma <- fit$scale # equals exp(Z %*% gamma) - Log Link
  
  
  # Degrees of freedom
  df <- modelB$df
  df_residual <- modelB$df.residual
  
  # Calculating logLik, Global Deviance, AIC, and SBC
  LLH <- LogLikelihood(y, mu, sigma)
  global_deviance <- -2 * LLH
  AIC <- global_deviance + 2 * df
  n <- nrow(Z)
  SBC <- global_deviance + log(n)
  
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
              knots_arrangement = attrZ$knots_arrangement
            ),
          number_basis_functions = attrZ$number_basis_functions
        ),
      weighted_basis =
        list(location = weighted_Z_loc,
             scale = weighted_Z_scale),
      weights =
        list(location = weights$location,
             scale = weights$scale),
      fitted =
        list(location = mu,
             scale = sigma),
      residuals = residuals,
      algorithm =
        list(
          type = "lmls-Package",
          estimation_method = "ML",
          iterations = modelB$iterations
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
        modelB$vcov,
      type = "B-Spline"
    )
  
  # Assign our own "SplineEstimation" class for which we have defined our own methods
  class(output) <- "SplineEstimation"
  
  return(output)
}
