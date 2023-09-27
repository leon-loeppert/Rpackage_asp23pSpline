####################################
# Setting up methods for our own 
# 'SplineEstimation' output class:
####################################

#' Setting SplineEstimation class
#' @import methods
#' @noRd
setClass("SplineEstimation")

#' Predict values based on spline model
#' @noRd
#' @export
predict.SplineEstimation <- function(object, newdata = NULL, which = "location", ...) {
  if(is.null(newdata)) {
    warning("No \"newdata\" vector provided. Returning the fitted values from the model output.")
    return(fitted(object, which = which))
  } else {
    # Extract necessary values
    m <- object$basis_matrix$knots$m
    l <- object$basis_matrix$degree
    knot_arrangement <- 
      ifelse(object$basis_matrix$knots$knots_arrangement == "equidistant", FALSE, TRUE)
    x <- object$data$x
    # Extend x-vector
    x_new <- c(x, newdata)
    length_x_new <- length(x_new)
    length_new <- length(newdata)
    # Create extended Basis
    Z <- CreateBasis(x_new, m = m, l = l, quantile_based = knot_arrangement)
    
    if (which == "location") {
      beta <- object$weights$location
      # Calculate new mu
      mu <- Z %*% beta
      # Extract predictions
      predictions <- mu[(length_x_new - length_new + 1) : length_x_new]
    } else if (which == "scale") {
      gamma <- object$weights$scale
      # Calculate new mu
      sigma <- exp(Z %*% gamma)
      # Extract predictions
      predictions <- sigma[(length_x_new - length_new + 1) : length_x_new]
    }
    return(predictions)
  }
}

# Get global deviance
#' deviance.SplineEstimation
#' 
#' Method that returns global deviance from an "SplineEstimation" output.
#' @noRd
#' @export
deviance.SplineEstimation <- function(object, ...) {
  object$goodness_of_fit$global_deviance
}

# Get AIC
#' AIC.SplineEstimation
#' 
#' Method that returns AIC from an "SplineEstimation" output.
#' @noRd
#' @export
AIC.SplineEstimation <- function(object, ..., k = 2) {
  object$goodness_of_fit$AIC
}

# Get BIC
#' BIC.SplineEstimation
#' 
#' Method that returns BIC from an "SplineEstimation" output.
#' @noRd
#' @export
BIC.SplineEstimation <- function(object, ...) {
  object$goodness_of_fit$BIC
}

# Get logLik
#' logLik.SplineEstimation
#' 
#' Method that returns Log-Likelihood from an "SplineEstimation" output.
#' @noRd
#' @export
logLik.SplineEstimation <- function(object, ...) {
  object$goodness_of_fit$logLik
}

# Get weights
#' coef.SplineEstimation
#' 
#' Method that returns coefficients from an "SplineEstimation" output.
#' @noRd
#' @export
coef.SplineEstimation <- function(object, which = "location", ...) {
  output <-
    if (which == "location") {
      object$weights$location
    } else {
      object$weights$scale
    }
  return(output)
}

# Get fitted values
#' fitted.SplineEstimation
#' 
#' Method that returns fitted values from an "SplineEstimation" output.
#' @noRd
#' @export
fitted.SplineEstimation <- function(object, which = "location", ...) {
  output <-
    if (which == "location") {
      object$fitted$location
    } else {
      object$fitted$scale
    }
  return(output)
}

# Get residuals
#' residuals.SplineEstimation
#' 
#' Method that returns residuals from an "SplineEstimation" output.
#' @noRd
#' @export
residuals.SplineEstimation <- function(object, ...) {
  object$residuals
}


# Summary function ----

#' summary.SplineEstimation
#' The summary method returns an output on the console which gives an overview over the 
#' object created by the SplineEstimation function.
#' @param estimation The object created by EstimateSplines()
#' @return The summary provides the estimation type used, informations about the underlying basis functions,
#' the used algorithm, deviance residuals, as well as the location coefficients(identity link) and 
#' scale coefficients (log link). Also, if used then penalization parameters are displayed and
#' number of observations, dfs and different criteria are given. 
#' @import stats
#' @export
#' @noRd
summary.SplineEstimation <- function(object, ...) {
  list2env(object, envir = environment())
  
  # Setting up data for residual deviance:
  residual_info <-
    c(
      Min. = min(residuals),
      "1st Qu." = unname(quantile(residuals, 0.25)),
      Median = median(residuals),
      "3rd Qu." = unname(quantile(residuals, 0.75)),
      Max = max(residuals)
    )
  
  # Setting up data for location coefficients (Estimates, SE, t, p, stars):
  basis_names <- colnames(basis_matrix$Z)
  loc_est <- weights$location
  loc_se <- sqrt(diag(vcov$location))
  loc_t <- loc_est / loc_se
  df_residual_loc <-
    ifelse(type == "B-Spline", df$residual, effective_df$residual)
  loc_p <- 2 * pt(-abs(loc_t), df = df_residual_loc)
  loc_star <-
    ifelse(loc_p <= 0.001, "***",
           ifelse(loc_p <= 0.01, "**",
                  ifelse(
                    loc_p <= 0.05, "*",
                    ifelse(loc_p <= 0.1, ".", "   ")
                  )))
  
  location_data <-
    data.frame(
      "Varname" = format(c("", basis_names), width = 4, justify = "left"),
      "Estimate" = format(c("Estimate", sprintf("%.3f", loc_est)), justify = "right"),
      "Std. Error" = format(c("Std. Error", sprintf("%.3f", loc_se)), justify = "right"),
      "t-value" = format(c("t-value", sprintf("%.3f", loc_t)), justify = "right"),
      "Pr(>|t|)" = format(c("Pr(>|t|)", sprintf("%.4f", loc_p)), justify = "right"),
      "Stars" = c("", loc_star)
    )
  
  # Setting up data for scale coefficients (Estimates, SE, t, p, stars):
  scale_est <- weights$scale
  scale_se <- sqrt(diag(vcov$scale))
  scale_t <- scale_est / scale_se
  
  Z <- basis_matrix$Z
  sigma <- fitted$scale
  w <- 1 / c(sigma) ^ 2
  W <- diag(w)
  tZ <- t(Z)
  tZW <- tZ %*% W
  
  if (type == "P-Spline") {
    lambda_sigma <- penalization_parameters$scale
    K <- penalization_parameters$penalty_matrix$K
    S_loc <-
      Z %*% chol2inv(chol(tZW%*% Z + lambda_sigma * K)) %*% tZW
  } else if (type == "B-Spline") {
    S_loc <- 
      Z %*% chol2inv(chol(tZW %*% Z)) %*% tZW
  }
  trS_loc <- sum(diag(S_loc))
  df_residual_scale <- N - trS_loc
  
  scale_p <- 2 * pt(-abs(scale_t), df = df_residual_scale)
  scale_star <-
    ifelse(scale_p <= 0.001, "***",
           ifelse(scale_p <= 0.01, "**",
                  ifelse(
                    scale_p <= 0.05, "*",
                    ifelse(scale_p <= 0.1, ".", "   ")
                  )))
  
  scale_data <-
    data.frame(
      "Varname" = format(c("", basis_names), width = 4, justify = "left"),
      "Estimate" = format(c("Estimate", sprintf("%.3f", scale_est)), justify = "right"),
      "Std. Error" = format(c("Std. Error", sprintf("%.3f", scale_se)), justify = "right"),
      "t-value" = format(c("t-value", sprintf("%.3f", scale_t)), justify = "right"),
      "Pr(>|t|)" = format(c("Pr(>|t|)", sprintf("%.4f", scale_p)), justify = "right"),
      "Stars" = c("", scale_star)
    )
  
  # Setting up console output: ----
  cat("==================================================================\n")
  cat("---------------   asp23pSpline Estimation Output   ---------------\n")
  cat("==================================================================\n")
  cat("\n")
  cat("Estimation type: '", type, "' | Family: 'Normal' | Method: '", algorithm$estimation_method, "'\n", sep = "")
  cat("\n")
  cat("== Basis:\n")
  cat(
    "Knots: ", basis_matrix$knots$m, " (", basis_matrix$knots$knots_arrangement, ")", 
    ifelse(algorithm$init_knots > basis_matrix$knots$m, paste(" - Automatic knot reduction from", 
           algorithm$init_knots, "to",  basis_matrix$knots$m), NULL),
    "\nDegree: ", basis_matrix$degree,
    " | Basis functions: ", basis_matrix$number_basis_functions, "\n", 
      sep = "")
  cat("\n")
  cat("== Algorithm:\n")
  cat("Type: '", algorithm$type, "'", sep = "")
  cat(" | Initialization: '", algorithm$init_method, "'\n", sep = "")
  if(type == "P-Spline") {
    cat("Lambda optimization criterion: '", algorithm$lambda_criterion, "'\n", sep = "")
  }
  if (algorithm$converged) {
    cat("Algorithm converged after", 
        ifelse(type == "B-Spline", 
               algorithm$iterations,
               paste(algorithm$iterations$outer, "outer")
               ),
               "iterations.\n")
  } else {
    cat("Algorithm did not converge after", 
        ifelse(type == "B-Spline", 
               algorithm$iterations,
               paste(algorithm$iterations$outer, "outer")
        ),
        "iterations.\n")
  }
  cat("\n")
  cat("== Deviance residuals:\n")
  cat(format(names(residual_info), width = 10, justify = "right"), "\n")
  cat(format(residual_info, width = 10, digits = 6), "\n")
  cat("\n")
  cat("== Location coefficients for basis (identity link):\n")
  for(row in 1:nrow(location_data)) {
    cat(unlist(location_data[row, ]), "\n")
  }
  cat("---\n")
  cat("Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1\n")
  cat("\n")
  cat("== Scale coefficients for basis (log link):\n")
  for(row in 1:nrow(scale_data)) {
    cat(unlist(scale_data[row, ]), "\n")
  }
  cat("---\n")
  cat("Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1\n")
  cat("\n")
  if(type == "P-Spline") {
    cat("------------------------------------------------------------------\n")
    cat("== Penalization parameters:\n")
    cat("Location:", format(sprintf("%.2f", penalization_parameters$location), width = 9, justify = "right"), "\n")
    cat("Scale   :", format(sprintf("%.2f", penalization_parameters$scale), width = 9, justify = "right"), "\n")
    cat("Order of penalty matrix:", penalization_parameters$penalty_matrix$order, "\n")
    cat("\n")
    cat("NOTE: With P-Splines additive smoothing terms are added.\n")
    cat("1) Std. error for smoothers are only for the linear effect.\n")
    cat("2) Std. error for linear terms may be inaccurate.\n")
    cat("------------------------------------------------------------------\n")
    cat("\n")
  }
  if(type == "B-Spline") {
    cat("Number of obervations      :", format(N, justify = "right", width = 7), "\n")
    cat("Degrees of freedom for fit :", format(sprintf("%.2f", df$fit), width = 7, justify = "right"), "\n")
    cat("Residual degrees of freedom:", format(sprintf("%.2f", df$residual), width = 7, justify = "right"), "\n")
  } else if (type == "P-Spline") {
    cat("Number of observations               :", format(N, justify = "right", width = 7), "\n")
    cat("Effective degrees of freedom for fit :", format(sprintf("%.2f", effective_df$fit), width = 7, justify = "right"), "\n")
    cat("Effective residual degrees of freedom:", format(sprintf("%.2f", effective_df$residual), width = 7, justify = "right"), "\n")
  }
  cat("\n")
  cat("Log-likelihood :", format(sprintf("%.2f", goodness_of_fit$logLik), width = 9, justify = "right"), "\n")
  cat("Global deviance:", format(sprintf("%.2f", goodness_of_fit$global_deviance), width = 9, justify = "right"), "\n")
  cat("AIC            :", format(sprintf("%.2f", goodness_of_fit$AIC), width = 9, justify = "right"), "\n")
  cat("BIC            :", format(sprintf("%.2f", goodness_of_fit$BIC), width = 9, justify = "right"), "\n")
  cat("==================================================================\n")

}
