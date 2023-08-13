# Simulationsstudie

count <- 1
data <- SimulateData(count)
x <- data$x
#n <- length(data$x)

# Real underlying functions
if(count == 1) {real <- sin(0.3*x) + 0.1*x }
if(count == 2) {real <- sin(0.2*x) + 0.1*x + 0.02*x^2 }
if(count == 3) {real <- 12 *sin(0.15* x)+0.3* x }
if(count == 4) {real <- tan(0.02*x) + 0.3*x +(0.2*x)^2 }
if(count == 5) {real <- sin(0.2*x) + 0.2*x }
if(count == 6) {real <- cos(0.4*x)}

z <- data$x 
y <- data$y
a <- min(z)
b <- max(z) 
m <- 15
l <- 3 
d <- m + l - 1


knots <- CreateKnots(a, b, m, equidistant = TRUE)
Z <- CreateBasis(z, a, b, m, l)
weighted_Z <- CreateWeightedBasis(l, d, z, knots, Z, data$y)
lambda <- 10
PLS_Z <- CreatePenalizedBasis(Z, real, d, lambda)


B_est <- apply(weighted_Z, 1, sum) # B spline mu hat
P_est <- apply(PLS_Z, 1, sum) # B spline mu hat


plot(data)
lines(x, P_est, type = "l", col = "forestgreen", lwd = 2)
lines(x, real, type = "l", col = "red", lwd = 2)


#######################
# Plot the estimated and real function
#######################

estimated_data <- data.frame(x, P_est)
real_function_data <- data.frame(x,real)

ggplot(data = data, aes(x = x, y = y)) +
  geom_point() +
  ggtitle("") +
  labs(subtitle = "Estimated P-Spline (red) and real underlying function (green)") +
  
  geom_line(data = estimated_data, aes (x = x, y = P_est ), colour = "red", linewidth = 1.2) +
  geom_line(data = estimated_data, aes (x = x, y = real), colour = "forestgreen" , linewidth = 1.2) +
  xlab("z-values") +
  ylab("B(z)") +
  
  theme(legend.position="top", plot.subtitle = element_text(hjust = 0.5)) +
  annotate("text", x=7, y=-0.2, label= "Estimated P-Spline", colour = "red", size = 3) +
  annotate("text", x=13.75, y=3, label= "Real underlying function", colour = "forestgreen", size = 3) 
  

#######################
# Plot different functions
#######################

plot(data)
lines(x, P_est, type = "l", col = "forestgreen", lwd = 2)
lines(x, real, type = "l", col = "red", lwd = 2)

#######################
# Check the estimation
#######################


## Bias : ----
bias <- mean(P_est - real)
bias

## Empirical Standard Deviation : ----
sqrt(1/(n-1)*sum((P_est - real))^2)

## MSA : ----
1/n * sum(P_est - real)^2


# Was ist zu variieren?

#sin(a*x) + b*x + rnorm(length(x), sd = c, mean = 0)
 # => z.B. a, b, c
# einheitliche Streuung
# unterschiedliche Streuung
# mit bias ohne bias ?
# lineare, quadratische Funktion





