# Appendix D - R Code

# Code 1 - Summary function
set.seed(9)

data <-
  GenerateData(
    n = 500,
    randomness = TRUE,
    min = 0,
    max = 25
  )
x <- data$x 
y <- data$y

m <- 30 # number of knots 
l <- 3 # degree of the Basis Functions

modelP <-
  EstimateSplines(
    x, y, 
    penalized = TRUE,
    knots = m, degree = l,
    quantile_based = FALSE,
    init_method = "WLS",
    lambda_criterion = "GAIC",
    trace = TRUE,
    knot_reduction = TRUE,
    init_lambda_sigma = 0,
    init_lambda_mu = 0
  ) 
summary(modelP)
