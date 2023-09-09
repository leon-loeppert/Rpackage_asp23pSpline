# B our algo

# Init beta and gamma:

data <- readRDS("daten.rds")
z <- data$x
y <- data$y

gammainfo <-  function(Z) 2 * crossprod(Z)
betainfo <- function(Z, sigma) crossprod(Z / sigma)

update_gamma <- function(gamma_old, Z, y, mu) {
  
  sigma_old <- exp(Z %*% gamma)
  score_gamma_old <- t(Z) %*% (((y - mu)/sigma_old)^2 - 1)
  gamma_new <- gamma_old + solve(gammainfo(Z)) %*% score_gamma_old
  return(gamma_new)
}

update_beta <- function(Z, y, gamma) {
  
  sigma <- exp(Z %*% gamma)
  W <- diag(1/c(sigma^2))
  beta_new <- solve(t(Z) %*% W %*% Z) %*% t(Z) %*% W %*% y
return(beta_new)
}

# CreateBasis
Z <- asp23pSpline:::CreateBasis(z = z, a = 0, b = 25, m = 6, l = 3)

# Init
beta <- solve(crossprod(Z)) %*% t(Z) %*% y
mu <- Z %*% beta

calc_s <- function(y, mu) {log(abs(y - mu)) + 0.635}
s <- calc_s(y, mu) 
gamma0 <- solve(crossprod(Z)) %*% t(Z) %*% s
sigma0 <- exp(s)
orig_sigma <- sigma0
W <- diag(1/c(sigma0^2))
beta0 <- solve(t(Z) %*% W %*% Z) %*% t(Z) %*% W %*% y
mu0 <- Z %*% beta0
# Plot
plot(z,y)
lines(z, mu0)
lines(z, mu0 + 1.96 * sigma0, lty = "dotted")
lines(z, mu0 - 1.96 * sigma0, lty = "dotted")

beta <- beta0
gamma <- gamma0
mu <- mu0
sigma <- sigma0

# Check LLH
LLHold <- asp23pSpline:::LogLikelihood(y, mu, sigma)
LLHold

LLH_old = 1
LLH_new = 0
while(all.equal(LLH_old, LLH_new, tolerance = 1e-8) != TRUE) {
  # Check LLH
  LLH_old <- asp23pSpline:::LogLikelihood(y, mu, sigma)
  cat(LLH_old)
  # Algo update Gamma
  gamma <- update_gamma(gamma, Z, y, mu)
  # Algo update beta
  beta <- update_beta(Z, y, gamma)
  # Calculate sigma and mu
  sigma <- exp(Z %*% gamma)
  mu <- Z %*% beta
  # Plot
  #lines(z, mu, col = "orange")
  #lines(z, mu + 1.96 * sigma, col = "orange", lty = "dotted")
  #lines(z, mu - 1.96 * sigma, col = "orange", lty = "dotted")
  # Check LLH
  LLH_new <- asp23pSpline:::LogLikelihood(y, mu, sigma)
  cat(LLH_new)
}
LLH_new*(-2)
lines(z, mu, col = "red")
lines(z, mu + 1.96 * sigma, col = "red", lty = "dotted", lwd = 4)
lines(z, mu - 1.96 * sigma, col = "red", lty = "dotted", lwd = 4)


lines(z, mu, col = "red", lwd = 2)

lines(z, mu , col = "red", lwd = 2)
# Compare with lmls
modelB <- asp23pSpline:::EstimateBSpline(Z, y)
lines(z, fitted(modelB)$location, col = "green", lwd = 4)
lines(z, fitted(modelB)$location + 1.96*fitted(modelB)$scale, col = "green", lty = "dotted", lwd = 4)
lines(z, fitted(modelB)$location - 1.96*fitted(modelB)$scale, col = "green", lty = "dotted", lwd = 4)

