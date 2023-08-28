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


