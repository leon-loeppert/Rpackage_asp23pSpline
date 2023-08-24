# Leons optimization for lambda
source("./R/Create_Basis_Functions.R")
source("./R/Plot_Functions.R")
source("./R/Helper_Functions.R")
source("./R/simulate_data.R")

data <- SimulateData(3000)
plot(data$x, data$y, type = "p")
# z <- data$x 
# a <- min(z) # left border; recommended to set min(z)
# b <- max(z) # right border; recommended to set max(z)
# m <- 40 # number of knots 
# l <- 3 # degree of the Basis Functions
# d <- m + l - 1
# 
# Z <- CreateBasis(z, a, b, m, l)
# y <- data$y


optimize_pspline <- function(Z, y, method = "asp23pSpline", criterion = "AIC", tolerance = 1e-8, h = 1e-5){
  
}
# Optimization using Generalized Cross Validation (GCV) - Minimizing MSE: ----

## Calculate MSE as target function: ----
spline_MSE <-
  function(y, Z, lambda){
    
    PLS_Z <- CreatePenalizedBasis(Z, y, lambda)
    f_hat <- apply(PLS_Z, 1, sum)
    
    d <- dim(Z)[2]
    D <- diffmatrix(d, 1)
    K <- t(D) %*% D 
    n <- dim(Z)[1]
    
    S <- Z %*% solve((t(Z) %*% Z) + (lambda * K)) %*% t(Z) # p. 469 - Smoother Matrix
    trS <- sum(diag(S))
    
    MSE <- 1/n * sum(((y-f_hat)/(1-trS/n))^2)
    
    return(MSE)
  }


# spline_MSE(data$y, Z, 0.5)


# Optimization algorithm: ----

# Quasi-Newton with secant approximation of first and second derivative:

approx_fd <- function(fun, lambda, h = 1e-5) {
  return((fun(y, Z, lambda + h) - fun(y, Z, lambda))/h)
}

approx_fd(spline_MSE, 0.5)


approx_sd <- function(fun, lambda, h = 1e-5) {
  second_derivative <- (fun(y, Z, lambda + h) - 2 * fun(y, Z, lambda) + fun(y, Z, lambda - h)) / (h^2)
  return(second_derivative)
}

approx_sd(spline_MSE, 0.5)


optimize <- function(fun, initial_lambda = 0, e = 1e-8){
  i <- 1
  delta <- Inf
  lambda <- initial_lambda
  
  while(delta > e){
    lambda <- lambda - approx_fd(fun, lambda) / approx_sd(fun, lambda)
    delta <- abs(approx_fd(fun, lambda))
    i <- i + 1
    cat(paste("Iteration", i, ": lambda =", lambda, "\n"))
  }
  cat(paste("The optimal lambda is", lambda, "and obtained after", i, "iterations.\n"))
  return(lambda)
}

optimize(spline_MSE)


# Alternative with optim() optimization alogirthm: ----

optim(par = 0, fn = spline_MSE, y = data$y, Z = Z, method = "BFGS")$par






# Optimization using Akaike Information Criterion (AIC) - Minimizing AIC: ----

spline_AIC <-
  function(y, Z, lambda){
    PLS_Z <- CreatePenalizedBasis(Z, y, lambda)
    f_hat <- apply(PLS_Z, 1, sum)
    
    D <- diffmatrix(d, 1)
    K <- t(D) %*% D 
    n <- length(f_hat)
    S <- Z %*% solve((t(Z) %*% Z) + (lambda * K)) %*% t(Z) # p. 469 - Smoother Matrix
    trS <- sum(diag(S))
    
    sigma_sq_hat <- sum((y-f_hat)^2)/n
    AIC <- n*log(sigma_sq_hat) + 2*(trS + 1)
    return(AIC)
  }

optim(par = 0, fn = spline_AIC, y = data$y, Z = Z, method = "BFGS")$par
optimize(spline_AIC)


#asp23pSpline