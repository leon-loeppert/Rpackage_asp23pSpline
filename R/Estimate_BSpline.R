# Estimation of B-Spline: ----

  # Performing calculation of weights and fitted values (location/scale) with lmls package
EstimateBSpline <- function(Z, y) {
  
  regdata <- data.frame(y = y, Z = Z)
  scale_formula <- as.formula(paste("~", paste(colnames(regdata)[-1], collapse = "+"), "-1"))
  B_model <- 
    tryCatch({
      lmls(location = y ~ . -1, scale = scale_formula, data = regdata)
    }, error = function(e) {
      lmls(location = y ~ . -1, scale = scale_formula, data = regdata, reltol = 0.01)
    }
    )
  
  weights <- B_model$coefficients
  
  weighted_Z_loc <- CreateWeightedBasis(Z, weights$location, purpose = "location")
  weighted_Z_scale <- CreateWeightedBasis(Z, weights$scale, purpose = "scale")
  
  fit <- B_model$fitted.values
  
  output <-
    list(
      data = 
        list(
          z = attributes(Z)$z,
          y = y
        ),
      basis_matrix = Z,
      weighted_basis =
        list(
          location = weighted_Z_loc,
          scale = weighted_Z_scale
        ),
      weights = 
        list(
          location = weights$location,
          scale = weights$scale
        ),
      fitted = 
        list(
          fitted_mu = fit$location,
          fitted_sigma = fit$scale
        )
    )
  
  class(output) <- "SplineEstimation"
  return(output)
}

