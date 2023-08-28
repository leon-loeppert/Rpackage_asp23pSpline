# Estimation of B-Spline: ----

  # Performing calculation of weights and fitted values (location/scale) with lmls package
EstimateBSpline <- function(Z, y) {

  regdata <- data.frame(y = y, Z = Z)
  scale_formula <- as.formula(paste("~", paste(colnames(regdata)[-1], collapse = "+"), "-1"))
  B_model <- NA

  B_model <- 
    tryCatch({
      lmls(location = y ~ . -1, scale = scale_formula, data = regdata)
    }, error = function(e) {
      reltol <- 0
      reltol_steps <- 0.005
      max_reltol <- 0.8
    
      while (reltol <= max_reltol) {
        reltol <- reltol + reltol_steps
        tryCatch({
          B_model <- lmls(location = y ~ . - 1, scale = scale_formula, data = regdata, reltol = reltol)
        }, error = function(e) {}
        )
        if(class(B_model) == "lmls") {break}
      }
      if(reltol > max_reltol) {
        stop("lmls package had problems calculating the weights.")
      }
      
      return(B_model)
      } 
    ) 
  
  weights <- B_model$coefficients
  
  weighted_Z_loc <- CreateWeightedBasis(Z, weights$location, parameter = "location")
  weighted_Z_scale <- CreateWeightedBasis(Z, weights$scale, parameter = "scale")
  
  fit <- B_model$fitted.values
  mu <- fit$location
  sigma <- fit$scale
  
  n <- nrow(Z)

  # Degrees of freedom
  df <- B_model$df
  df_residual <- B_model$df.residual
  
  # Calculating loglik, global deviance, AIC and SBC
  LLH <- LogLikelihood(y, mu, sigma)
  global_deviance <- -2 * LLH
  AIC <- global_deviance + 2 * df
  SBC <- global_deviance + log(n)
  
  # Calculate residuals
  residuals <- y - mu
  
  output <-
    list(
      data = 
        list(
          z = attributes(Z)$z,
          y = y
        ),
      N = n,
      basis_matrix = 
        list(
          Z = Z,
          degree = attributes(Z)$degree,
          knots = attributes(Z)$knots,
          number_basis_functions = attributes(Z)$number_basis_functions
      ),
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
          location = mu,
          scale = sigma
        ),
      residuals = residuals,
      algorithm = 
        list(
          iterations = B_model$iterations
        ),
      goodness_of_fit = 
        list(
          global_deviance = global_deviance,
          logLik = LLH,
          AIC = AIC,
          SBC = SBC
        ),
      df = 
        list(
          fit = df,
          residual = df_residual
        ),
      type = "B-Spline"
    )
  
  class(output) <- "SplineEstimation"
  return(output)
}

