# Estimation of B-Spline: ----

  # Performing calculation of weights and fitted values (location/scale) with lmls package
EstimateBSpline <- function(Z, y) {
  
  regdata <- data.frame(y = y, Z = Z)
  scale_formula <- as.formula(paste("~", paste(colnames(regdata)[-1], collapse = "+"), "-1"))
  B_model <- NA
  
  B_model <- 
    tryCatch(
      lmls(location = y ~ . -1, scale = scale_formula, data = regdata), 
      error = function(e) {
      # When facing error or warning (no convergence): reduce number of knots by 1
      z <- attributes(Z)$z
      a <- attributes(Z)$interval[1]
      b <- attributes(Z)$interval[2]
      l <- attributes(Z)$degree
      m_init <- attributes(Z)$knots
      m <- m_init
      while (m > 1) {
        m <- m - 1
        tryCatch({
          Z <- CreateBasis(z, a, b, m, l)
          regdata <- data.frame(y = y, Z = Z)
          scale_formula <- as.formula(paste("~", paste(colnames(regdata)[-1], collapse = "+"), "-1"))
          B_model <- lmls(location = y ~ . - 1, scale = scale_formula, data = regdata)
          break # This is reached when no error or warning is returned anymore. Breaking loop and returning "lmls" output.
        },
        error = function(e) {
        },
        warning = function(w) {
          B_model <- NULL
          }
        )
      }
      if(class(B_model) != "lmls") {
        stop("Something went wrong while calculating the B-Spline model with the lmls package.")
      }
      warning("The inital number of knots m = ", m_init, " was too large and led to numerical issues. ",
              "It was automatically reduced to m = ", m, " knots and the Z-matrix was recalculated. ",
              "You can access the new Z-matrix in the estimation output.")
      Z <<- Z
      return(B_model)
      } 
    )
  
  # Calculate weighted basis matrix for location and scale:
  weights <- B_model$coefficients
  
  weighted_Z_loc <- CreateWeightedBasis(Z, weights$location, parameter = "location")
  weighted_Z_scale <- CreateWeightedBasis(Z, weights$scale, parameter = "scale")
  
  # Calculate mu and sigma:
  fit <- B_model$fitted.values
  mu <- fit$location
  sigma <- fit$scale

  # Degrees of freedom
  df <- B_model$df
  df_residual <- B_model$df.residual
  
  # Calculating loglik, global deviance, AIC and SBC
  LLH <- LogLikelihood(y, mu, sigma)
  global_deviance <- -2 * LLH
  AIC <- global_deviance + 2 * df
  n <- nrow(Z)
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

