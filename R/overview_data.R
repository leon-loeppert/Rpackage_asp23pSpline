par(mfrow = c(3, 3))

dat <- SimulateData(1)
plot(dat)
dat <- SimulateData(2)
plot(dat)
dat <- SimulateData(3)
plot(dat)
dat <- SimulateData(4)
plot(dat)
dat <- SimulateData(5)
plot(dat)
dat <- SimulateData(6)
plot(dat)
dat <- SimulateData(7)
plot(dat)
dat <- SimulateData(8)
plot(dat)
dat <- SimulateData(9)
plot(dat)

par(mfrow = c(1, 1))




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
m <- 15
l <- 3 
d <- m + l - 1
lambda <- 0

knots <- CreateKnots(a, b, m, equidistant = TRUE)
Z <- CreateBasis(z, a, b, m, l)
weighted_Z <- CreateWeightedBasis(l, d, z, knots, Z, y)
PLS_Z <- CreatePenalizedBasis(Z, real, d, lambda)


B_est <- apply(weighted_Z, 1, sum) # B spline mu hat
P_est <- apply(PLS_Z, 1, sum) # P spline mu hat



plot(data)
lines(x, B_est, type = "l", col = "forestgreen", lwd = 2)
lines(x, y = real, type = "l", col = "red", lwd = 2)
title(main = count)


}


par(mfrow = c(1,1))
