####################################
# Testing
# Setting up methods for our own
# 'SplineEstimation' output class:
####################################

test_that("Class_SplineEstimation works", {
  set.seed(123)
  data <-
    GenerateData(
      n = 200,
      randomness = TRUE,
      min = 0,
      max = 25,
      ordered = TRUE
    )
  z <- data$x
  y <- data$y
  
  modelB <- suppressWarnings(
    EstimateSplines(
      z,
      y,
      penalized = TRUE,
      knots = sample(10:20, 1),
      degree = sample(2:3, 1),
      quantile_based = FALSE,
      trace = FALSE
    )
  )
  modelP <- suppressWarnings(
    EstimateSplines(
      z,
      y,
      penalized = TRUE,
      knots = sample(10:20, 1),
      degree = sample(2:3, 1),
      quantile_based = FALSE,
      trace = FALSE
    )
  )
  modelP_quantile <- suppressWarnings(
    EstimateSplines(
      z,
      y,
      penalized = TRUE,
      knots = sample(10:20, 1),
      degree = sample(2:3, 1),
      quantile_based = TRUE,
      trace = FALSE
    )
  )
  
  ##TESTING THE FUNCTIONS AVAILABLE
  # deviance()
  expect_silent(deviance(modelB))
  expect_silent(deviance(modelP))
  expect_silent(deviance(modelP_quantile))
  expect_equal(deviance(modelB), modelB$goodness_of_fit$global_deviance)
  expect_equal(deviance(modelP), modelP$goodness_of_fit$global_deviance)
  expect_equal(deviance(modelP_quantile),
               modelP_quantile$goodness_of_fit$global_deviance)
  
  # AIC()
  expect_silent(AIC(modelB))
  expect_silent(AIC(modelP))
  expect_silent(AIC(modelP_quantile))
  expect_equal(AIC(modelB), modelB$goodness_of_fit$AIC)
  expect_equal(AIC(modelP), modelP$goodness_of_fit$AIC)
  expect_equal(AIC(modelP_quantile), modelP_quantile$goodness_of_fit$AIC)
  
  # logLik()
  expect_silent(logLik(modelB))
  expect_silent(logLik(modelP))
  expect_silent(logLik(modelP_quantile))
  expect_equal(logLik(modelB), modelB$goodness_of_fit$logLik)
  expect_equal(logLik(modelP), modelP$goodness_of_fit$logLik)
  expect_equal(logLik(modelP_quantile),
               modelP_quantile$goodness_of_fit$logLik)
  
  # coef()
  expect_silent(coef(modelB, "location"))
  expect_silent(coef(modelP, "scale"))
  expect_silent(coef(modelP_quantile))
  expect_equal(coef(modelB, "location"), modelB$weights$location)
  expect_equal(coef(modelP, "location"), modelP$weights$location)
  expect_equal(coef(modelP_quantile, "scale"),
               modelP_quantile$weights$scale)
  
  # fitted()
  expect_silent(fitted(modelB, "scale"))
  expect_silent(fitted(modelP, "location"))
  expect_silent(fitted(modelP_quantile))
  expect_equal(fitted(modelB, "scale"), modelB$fitted$scale)
  expect_equal(fitted(modelP, "scale"), modelP$fitted$scale)
  expect_equal(fitted(modelP_quantile, "location"),
               modelP_quantile$fitted$location)
  
  # residuals()
  expect_silent(residuals(modelB))
  expect_silent(residuals(modelP))
  expect_silent(residuals(modelP_quantile))
  expect_equal(residuals(modelB), modelB$residuals)
  expect_equal(residuals(modelP), modelP$residuals)
  expect_equal(residuals(modelP_quantile), modelP_quantile$residuals)
  
  # summary()
  expect_no_message(summary(modelB))
  expect_no_message(summary(modelP))
  expect_no_message(summary(modelP_quantile))
  
  # WRONG INPUT
  expect_error(AIC(data))
  expect_error(logLIK(data))
  expect_error(predict(data))
  
})
