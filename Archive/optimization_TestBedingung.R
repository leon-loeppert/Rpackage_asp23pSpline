# Teste mal optim() mit den functions

d <- dim(Z)[2]
D <- diffmatrix(d, 1)
K <- t(D) %*% D
n <- dim(Z)[1]

target <- 
  function(lambda) {
    PLS_Z <- CreatePenalizedBasis(Z, y, lambda)
    f_hat <- SplinePredict(PLS_Z)
    
    S <-
      Z %*% solve((t(Z) %*% Z) + (lambda * K)) %*% t(Z) # p. 469 - Smoother Matrix
    trS <- sum(diag(S))
    
    MSE <- 1 / n * sum(((y - f_hat) / (1 - trS / n)) ^ 2)
    
    return(MSE)
  }

target <- 
  function(lambda) {
    PLS_Z <- CreatePenalizedBasis(Z, y, lambda)
    f_hat <- SplinePredict(PLS_Z)
    
    S <- Z %*% solve((t(Z) %*% Z) + (lambda * K)) %*% t(Z) # p. 469 - Smoother Matrix
    trS <- sum(diag(S))
    
    sigma_sq_hat <- sum((y - f_hat) ^ 2) / n
    AIC <- n * log(sigma_sq_hat) + 2 * (trS + 1)
    return(AIC)
  }

optim(par = 0, fn = target, method = "BFGS")
optim(par = 0, fn = target, method = "CG")
optim(par = 0, fn = target, method = "Brent", lower = 0, upper = 30)
optim(par = 0, fn = target, method = "L-BFGS-B")
optim(par = 0, fn = target, method = "Nelder-Mead")

Optimize_pSpline(Z, y, method = "asp23pSpline", criterion = "AIC")
