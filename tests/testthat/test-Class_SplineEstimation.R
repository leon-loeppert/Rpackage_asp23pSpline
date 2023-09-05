####################################
# Testing
# Setting up methods for our own 
# 'SplineEstimation' output class:
####################################

test_that("Class_SplineEstimation works", {
  
  data <-
    GenerateData(
      n = 500,
      randomness = TRUE,
      min = 0,
      max = 25,
      ordered = TRUE
    )
  z <- data$x 
  y <- data$y
  
  modelB <- EstimateSplines(z, y, 
                            knots = sample(2:40,1), degree = sample(1:5,1),
                            quantile_based = FALSE,
                            spline_type = "B")
  modelP <- EstimateSplines(z, y, 
                            knots = sample(2:40,1), degree = sample(1:5,1),
                            quantile_based = FALSE,
                            spline_type = "P", trace = F)
  modelP_quantile <- EstimateSplines(z, y, 
                            knots = sample(2:40,1), degree = sample(1:5,1),
                            quantile_based = TRUE,
                            spline_type = "P", trace = F)
  
  ##TESTING THE FUNCTIONS AVAILABLE
  #deviance()
  expect_silent(deviance(modelB))
  expect_silent(deviance(modelP))
  expect_silent(deviance(modelP_quantile))
  expect_equal(deviance(modelB), modelB$goodness_of_fit$global_deviance)
  expect_equal(deviance(modelP), modelP$goodness_of_fit$global_deviance)
  expect_equal(deviance(modelP_quantile), modelP_quantile$goodness_of_fit$global_deviance)
  
  #AIC()
  expect_silent(AIC(modelB))
  expect_silent(AIC(modelP))
  expect_silent(AIC(modelP_quantile))
  expect_equal(AIC(modelB), modelB$goodness_of_fit$AIC)
  expect_equal(AIC(modelP), modelP$goodness_of_fit$AIC)
  expect_equal(AIC(modelP_quantile), modelP_quantile$goodness_of_fit$AIC)
  
  #logLik()
  expect_silent(logLik(modelB))
  expect_silent(logLik(modelP))
  expect_silent(logLik(modelP_quantile))
  expect_equal(logLik(modelB), modelB$goodness_of_fit$logLik)
  expect_equal(logLik(modelP), modelP$goodness_of_fit$logLik)
  expect_equal(logLik(modelP_quantile), modelP_quantile$goodness_of_fit$logLik)
  
  #coef()
  expect_silent(coef(modelB))
  expect_silent(coef(modelP))
  expect_silent(coef(modelP_quantile))
  expect_equal(coef(modelB), modelB$weights)
  expect_equal(coef(modelP), modelP$weights)
  expect_equal(coef(modelP_quantile), modelP_quantile$weights)
  
  #predict()
  expect_silent(predict(modelB))
  expect_silent(predict(modelP))
  expect_silent(predict(modelP_quantile))
  expect_equal(predict(modelB), modelB$fitted)
  expect_equal(predict(modelP), modelP$fitted)
  expect_equal(predict(modelP_quantile), modelP_quantile$fitted)
  
  #residuals()
  expect_silent(residuals(modelB))
  expect_silent(residuals(modelP))
  expect_silent(residuals(modelP_quantile))
  expect_equal(residuals(modelB), modelB$residuals)
  expect_equal(residuals(modelP), modelP$residuals)
  expect_equal(residuals(modelP_quantile), modelP_quantile$residuals)
  
  #summary()
  expect_no_message(summary(modelB))
  expect_no_message(summary(modelP))
  expect_no_message(summary(modelP_quantile))
  
  ##WRONG INPUT
  expect_error(AIC(data))
  expect_error(logLIK(data))
  expect_error(predict(data))
  
})
