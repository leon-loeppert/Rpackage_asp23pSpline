daten <- asp23pSpline:::GenerateData(n = 500, 0 , 25)
daten <- readRDS("daten.rds")
z <- daten$x
y <- daten$y

m <- 30
l <- 3
quantile_based <- FALSE

#Z <- asp23pSpline:::CreateBasis(z = z, a = 0, b = 25, m = 30, l = 3)
#init <- InitializeOptim(Z,
#                        y,
#                        spline_type = "B",
#                        init_method = "wls",
#                        trace = TRUE,
#                        order_penalty_matrix = 2)
#list2env(init, envir = environment())



modelB <-
      EstimateBSpline(
        z, y,
        knots = m,
        degree = l,
        quantile_based = FALSE,
        init_method = "wls", 
        outer_tol = 1e-5,
        maxit_outer = 100,
        trace = TRUE
      )
modelB <-
  EstimateSplines(
  z, y, init_method = "wls", 
  spline_type = "B"
)

PlotSplines(modelB)





## mu und sigma wie Hannes Riebl
## Init
beta <- solve(crossprod(Z)) %*% t(Z) %*% y
mu <- Z %*% beta

calc_s <- function(y, mu) {log(abs(y - mu)) + 0.635}
s <- calc_s(y, mu) 
gamma0 <- solve(crossprod(Z)) %*% t(Z) %*% s
sigma0 <- exp(s)
W <- diag(1/c(sigma0^2))
beta0 <- solve(t(Z) %*% W %*% Z) %*% t(Z) %*% W %*% y
mu0 <- Z %*% beta0

mu <- mu0
sigma <- sigma0

orig_sigma <- sigma

modelP <- outer_iteration(Z, y, maxit_outer = 10000)



plot(z, y)
lines(z, modelP$mu, col = "purple")
lines(z, modelP$mu + 1.96 * modelP$sigma, col = "purple", lty = "dotted", lwd = 5)
lines(z, modelP$mu - 1.96 * modelP$sigma, col = "purple", lty = "dotted", lwd = 5)

