# Leons optimization for lambda
source("./R/Create_Basis_Functions.R")
source("./R/Plot_Functions.R")
source("./R/Helper_Functions.R")
source("./R/simulate_data.R")


# Using Generalized Cross Validation (GCV) - Fahrmeier Book: ----

data <- SimulateData(30000)
plot(data$x, data$y, type = "p")
z <- data$x 
a <- min(z) # left border; recommended to set min(z)
b <- max(z) # right border; recommended to set max(z)
m <- 40 # number of knots 
l <- 3 # degree of the Basis Functions
d <- m + l - 1
knots <- CreateKnots(a, b, m, equidistant = TRUE)
Z <- CreateBasis(z, a, b, m, l)
weighted_Z <- CreateWeightedBasis(l, d, z, knots, Z, data$y)
PlotSpline(l, m, weighted_Z, z, data, lambda, penalized = FALSE)

# For Smoother Matrix:
lambda <- 1
D <- diffmatrix(d, 1) # First difference matrix of size k
K <- t(D) %*% D #the k-th order penalty matrix K

GCV <- data.frame(lambda = NA, MSE = NA)
n <- length(data$x)
i <- 1
MSE <- NA
MSE_prev <- NA
lambda_seq <- seq(0, 10, 0.1)

while(MSE_prev >= MSE | is.na(MSE_prev)){
    lambda <- lambda_seq[i]
    MSE_prev <- MSE
    PLS_Z <- CreatePenalizedBasis(Z, data$y, lambda)
    f_hat <- apply(PLS_Z, 1, sum)
    
    S <- Z %*% solve((t(Z) %*% Z) + (lambda * K)) %*% t(Z) # p. 469 - Smoother Matrix
    trS <- sum(diag(S))
    
    MSE <- 1/n * sum(((data$y-f_hat)/(1-trS/n))^2)
    GCV <- rbind(GCV, c(lambda, MSE))
    i <- i + 1
}
GCV <- GCV[-1,]

GCV
plot(GCV$lambda, GCV$MSE, type = "l")



# Alternative with optim()

MSE <- 
  function(f, lambda, Z, K, n){
    PLS_Z <- CreatePenalizedBasis(Z, data$y, lambda)
    f_hat <- apply(PLS_Z, 1, sum)
    
    S <- Z %*% solve((t(Z) %*% Z) + (lambda * K)) %*% t(Z)
    trS <- sum(diag(S))
    result <- 1/n * sum(((f-f_hat)/(1-trS/n))^2)
    return(result)
  }
MSE(data$y, 1, Z, K, n)

optim(par = 0, fn = MSE, f = data$y, Z = Z, K=K, n=n, method = "BFGS")

# Alternative with manual newton raphson optim. algorithm (sind nur Versuche):
derivative <-
  function(y,Z,lambda,K, n){
    T0 <- solve(t(Z)%*%Z+lambda*K)
    t1 <- T0 %*% t(Z)%*%y
    t2 <- 1-sum(diag((Z%*%T0%*%t(Z))))/n
    t3 <- y - Z %*% t1
    
    result <-
      (2/(t2^2))*t3*(Z%*%T0%*%K%*%t1) - (2/(t2^3*n))*sum(diag((K%*%T0%*%t(Z)%*%Z%*%T0)))*(t3 * t3)
    return(result)
  }

lamb <- 0.5
df <- sum(derivative(data$y, Z, lamb, K,n))/n

a <- GCV$MSE[GCV$lambda == lamb] - df*GCV$lambda[GCV$lambda == lamb]
a

liney <- a+df*seq(0,10,0.1)
liney
lines(seq(0,10,0.1), liney)

optmization_algorithm <- function(fun, dfun, x0, e){
  mse <- fun(data$y, x0, Z, K, n)
  delta <- abs(mse)
  while(delta > e){
    x0 <- x0 - fun(data$y, x0, Z, K, n) / sum(dfun(data$y, Z, x0, K,n))/n
    delta <- abs(fun(data$y, x0, Z, K, n))
  }
  return(x0)
}

newton_raphson(MSE, derivative, 0, 0.0001)

num_iterations <- 1000
e <- 0.0001

#Momentum-based Gradient Descent?
# SGD?
#https://machinelearningmastery.com/tour-of-optimization-algorithms/#:~:text=Differential%20Objective%20Function-,Optimization%20Algorithms,maximum%20output%20of%20the%20function.
gradient_descent <-
  function(gradient, initial_theta, initial_rate, e, num_iterations, decay, alpha, beta){
    i <- 1
    theta <- initial_theta
    #v <- 0
    
    delta <- Inf
    while(e < delta){
      #learning_rate <- initial_rate * (1 / (1 + decay * i))
      learning_rate <- initial_rate
 
      #v <- beta*v + (1-beta)*sum(gradient(data$y, Z, theta, K,n))/n
      theta_old <- theta
      theta <- theta - learning_rate*sum(gradient(data$y, Z, theta, K,n))/n
      
      #delta <- abs(MSE(data$y, theta_old, Z, K, n) - MSE(data$y, theta, Z, K, n))
      delta <- abs(theta_old - theta)
      i <- i+1
      cat(paste("Iteration", i, ": lambda = ", theta, "\n"))
    }
    return(theta)
  }

gradient_descent(derivative, 0, 0.999, 0.0001, 2000, 0.001, 0.01, 0.9)

# SDG:

stochastic_gradient_descent <-
  function(gradient, initial_theta, initial_rate, e, num_iterations, batch_size = 32, decay){
    i <- 1
    theta <- initial_theta
    learning_rate <- initial_rate
    delta <- Inf
    while(e < delta){
      index <- sample(1:n, replace = FALSE)
      data <- data[index, ]
      learning_rate <- initial_rate * (1 / (1 + decay * i))
      #Z <- Z[index, ]
      for(batch in seq(1, n, batch_size)){
        mini_batch_y <- data$y[batch:min(batch+batch_size-1, n)]
        mini_batch_Z <- CreateBasis(data$x[batch:min(batch+batch_size-1, n)], a, b, m, l)
        n2 <- length(mini_batch_y)
        
        theta_old <- theta
        theta <- theta - learning_rate*sum(gradient(mini_batch_y, mini_batch_Z, theta, K,n2))/n2
        delta <- abs(theta_old - theta)
        if(e >= delta){return(theta)}
        }
      
      i <- i+1
      cat(paste("Iteration", i, ": lambda = ", theta, "\n"))
    }
    return(theta)
  }

stochastic_gradient_descent(derivative, 0.1, 0.1999, 0.00001, 10000, batch_size = 32, decay = 0.01)


# Quasi Newton with Approximation of second derrivative: (Taylor)
ddf <- function(f, x, h = 1e-8) {
  return(((sum(f(data$y, Z, x+h, K,n))/n - 2 * sum(f(data$y, Z, x, K,n))/n + sum(f(data$y, Z, x-h, K,n))/n)) / (h * h))
}

ddf(derivative, 0.01)

new_raph <- function(dfun, ddfun, x0, e){
  ableitung <- sum(dfun(data$y, Z, x0, K, n))/n
  delta <- abs(ableitung)
  while(delta > e){
    x0 <- x0 - (sum(dfun(data$y, Z, x0, K, n))/n) / ddf(derivative, x0)
    delta <- abs(dfun(data$y, x0, Z, K, n))
  }
  return(x0)
}

new_raph(derivative, ddf, 0.1, 0.0001)


deriv <- c()
for(lambda in seq(0.1, 5, 0.1)){
  
  deriv <- cbind(deriv, sum(derivative(y, Z, lambda, K, n))/n)
}
plot(seq(0.1,5,0.1), deriv)
ddf(derivative, 0.02)

