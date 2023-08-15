
# First approach (not really an algorithm - evaluate MSE for every lambda in a sequence)

# For Smoother Matrix:
D <- diffmatrix(d, 1) # First difference matrix of size k
K <- t(D) %*% D #the k-th order penalty matrix K

GCV <- data.frame(lambda = NA, MSE = NA)
n <- length(data$x)
i <- 1
MSE <- NA
MSE_prev <- NA
lambda_seq <- seq(0, 10, 0.01)

while(MSE_prev >= MSE | is.na(MSE_prev)){
  lambda <- lambda_seq[i]
  MSE_prev <- MSE
  PLS_Z <- CreatePenalizedBasis(Z, data$y, lambda)
  f_hat <- apply(PLS_Z, 1, sum)
  
  S <- Z %*% solve((t(Z) %*% Z) + (lambda * K)) %*% t(Z) # p. 469 - Smoother Matrix
  trS <- sum(diag(S))
  
  MSE <- 1/n * sum(((data$y-f_hat)/(1-trS/n))^2)
  GCV <- rbind(GCV, c(lambda, MSE))
  
  cat(paste("Iteration", i, ": lambda =", lambda, "\n"))
  i <- i + 1
}
GCV <- GCV[-1,]

optimal_lambda <- GCV[nrow(GCV) - 1, 1]
optimal_lambda
plot(GCV$lambda, GCV$MSE, type = "l")
points(optimal_lambda, MSE(data$y, optimal_lambda, Z))




dMSE <- c()
lambda_seq <- seq(0,1,0.01)
for(lambda in lambda_seq){
  dMSE <- c(dMSE, exact_fd(data$y, Z, lambda))
}
plot(lambda_seq, dMSE, type = "l")



b_approx <- approx_fd(spline_MSE, 0.5)
b_approx
a_approx <- spline_MSE(data$y, Z, 0.5) - b_approx*0.5
abline(a_approx, b = approx_fd(spline_MSE, 0.5), col = "red")

b_exact <- exact_fd(data$y, Z, 0.5)
b_exact
a_exact <- spline_MSE(data$y, Z, 0.5) - b_exact*0.5
abline(a, b = exact_fd(data$y, Z, 0.5), col = "green")





#Momentum-based Gradient Descent?
# SGD?

# Gradient descent optimization algorithm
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
      theta <- theta - learning_rate*gradient(data$y, Z, theta, K,n)
      
      #delta <- abs(MSE(data$y, theta_old, Z, K, n) - MSE(data$y, theta, Z, K, n))
      delta <- abs(theta_old - theta)
      i <- i+1
      cat(paste("Iteration", i, ": lambda = ", theta, "\n"))
    }
    return(theta)
  }

gradient_descent(derivative, 0, 0.99, 0.00001,        num_iterations = 2000, decay = 0.001, alpha = 0.01, beta = 0.9)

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

stochastic_gradient_descent(derivative, 0.1, 0.99, 0.00000001, 10000, batch_size = 32, decay = 0.01)
