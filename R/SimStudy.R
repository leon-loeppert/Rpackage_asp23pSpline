# Simulationsstudie


x <- seq(0,25,0.01)
n <- length(x)
real <- sin(0.3*x) + 0.1*x # Real underlying function

z <- x 
a <- min(z)
b <- max(z) 
m <- 15
l <- 3 
d <- m + l - 1
knots <- CreateKnots(a, b, m, equidistant = TRUE)
Z <- CreateBasis(z, a, b, m, l)
weighted_Z <- CreateWeightedBasis(l, d, z, knots, Z, real)
lambda <- 10
PLS_Z <- CreatePenalizedBasis(Z, real, d, lambda)



B_est <- apply(weighted_Z, 1, sum) # B spline mu hat
P_est <- apply(PLS_Z, 1, sum) # B spline mu hat


plot(x, P_est, type = "l", col = "green")
lines(x, real, type = "l", col = "red")

# Bias
bias <- mean(P_est - real)
bias

# Empirical Standard Deviation
sqrt(1/(n-1)*sum((P_est - real))^2)

# MSE
1/n * sum(P_est - real)^2


# Was ist zu variieren?

#sin(a*x) + b*x + rnorm(length(x), sd = c, mean = 0)
 # => z.B. a, b, c
# einheitliche Streuung
# unterschiedliche Streuung
# mit bias ohne bias ?
# lineare, quadratische Funktion





