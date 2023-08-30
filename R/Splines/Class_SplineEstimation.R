setClass("SplineEstimation")

AIC.SplineEstimation <- function(estimation) {
  estimation$goodness_of_fit$AIC
}

logLik.SplineEstimation <- function(estimation) {
  estimation$goodness_of_fit$logLik
}

summary.SplineEstimation <- function(estimation) {
  cat("WIP")
}

coef.SplineEstimation <- function(estimation) {
  estimation$weights
}

predict.SplineEstimation <- function(estimation) {
  estimation$fitted
}

residuals.SplineEstimation <- function(estimation) {
  estimation$residuals
}

summary.SplineEstimation <- function(obj){
  
  cat("==============================================================\n")
  cat("------------------------", obj$type, "----------------------------\n")
  cat("==============================================================\n")
  
  # @laura add the data from the start
  cat("\n")
  cat("Data\n")
  cat("Inital: \n")
  cat("                   degree: ", obj$inital$degree, "\n")
  cat("                    knots: ", obj$inital$knots, "\n")
  cat("number of basis functions: ", obj$inital$number_basis_functions, "\n")
  cat("--------------------------------------------------------------\n")
  
  if(obj$type == "B-Spline") {
    
    cat(" \n")
    cat("Number of observations:", obj$N,"\n")
    cat("the algorithm took", obj$algorithm$iterations, "iterations to converge\n")
    cat(" \n")
    cat("Goodness of fit :\n")
    cat("        global deviance:", obj$goodness_of_fit$global_deviance,"\n")
    cat("                 loglik:", obj$goodness_of_fit$loglik,"\n")
    cat("                    AIC:", obj$goodness_of_fit$AIC,"\n")
    cat("                    SBC:", obj$goodness_of_fit$SBC,"\n")
    cat(" \n")
    cat(obj$df$fit, "df in the fit and", obj$df$residual, "df in the residuals\n")
    cat(" \n")
    
  }
  else if(obj$type == "P-Spline") {
    
    cat(" \n")
    cat("Penalization parameters:\n")
    cat("               location", obj$penalization_parameters$location, " \n")
    cat("                  scale", obj$penalization_parameters$scale, " \n")
    
    cat(" \n")
    cat("Number of observations:", obj$N,"\n")
    cat("the outer algorithm took", obj$algorithm$iterations$outer, "iterations to converge\n")
    cat("the inner mu avg algorithm took", obj$algorithm$iterations$inner_mu_avg, "iterations to converge\n")
    cat("the inner sigma avg algorithm took", obj$algorithm$iterations$inner_mu_avg, "iterations to converge\n")
    cat(" \n")
    cat("--------------------------------------------------------------\n")
    cat("\n")
    cat("Goodness of fit :\n")
    cat("         global deviance", obj$goodness_of_fit$global_deviance,"\n")
    cat("                  loglik", obj$goodness_of_fit$loglik,"\n")
    cat("                     AIC", obj$goodness_of_fit$AIC,"\n")
    cat("                     SBC", obj$goodness_of_fit$SBC,"\n")
    cat(" \n")
    cat("--------------------------------------------------------------\n")
    cat("\n")
    cat(obj$effective_df$fit, "effective df in the fit and \n")
    cat(obj$effective_df$residual, "effective df in the residuals\n")
    cat(" \n")
    
  }
}
