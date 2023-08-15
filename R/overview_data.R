
#----------------------
## plot the data : ----
par(mfrow = c(3, 3))

for (count in 1:9) {
dat <- SimulateData(count)
plot(dat)
}

par(mfrow = c(1, 1))


#----------------------
## plot the data : ----
## real vs. estimated p-spline

par(mfrow = c(2, 3))

for (count in 1:6) {

data <- SimulateData(count)
x <- data$x

# Real underlying functions
if(count == 1) {real <- sin(0.3*x) + 0.1*x }
if(count == 2) {real <- sin(0.2*x) + 0.1*x + 0.02*x^2 }
if(count == 3) {real <- 12 *sin(0.15* x)+0.3* x }
if(count == 4) {real <- 10* cos(0.3 *x)+34 }
if(count == 5) {real <- sin(0.2*x) + 0.2*x }
if(count == 6) {real <- cos(0.4*x)}

z <- data$x 
y <- data$y
a <- min(z)
b <- max(z) 
m <- 40
l <- 3 
d <- m + l - 1
lambda <- 0

knots <- CreateKnots(a, b, m, equidistant = TRUE)
Z <- CreateBasis(z, a, b, m, l)
<<<<<<< HEAD
weighted_Z <- CreateWeightedBasis(Z, y)
PLS_Z <- CreatePenalizedBasis(Z, real, d, lambda)
=======
weighted_Z <- CreateWeightedBasis(l, d, z, knots, Z, y)
PLS_Z <- CreatePenalizedBasis(Z, real, lambda)
>>>>>>> 5c9a1a8db61da5a627279b6434357064922b57f1


B_est <- apply(weighted_Z, 1, sum) # B spline mu hat
P_est <- apply(PLS_Z, 1, sum) # P spline mu hat



plot(data)
lines(x, P_est, type = "l", col = "blue", lwd = 2)
lines(x, B_est, type = "l", col = "forestgreen", lwd = 2)
lines(x, y = real, type = "l", col = "red", lwd = 2)
title(main = count)


}

par(mfrow = c(1,1))
