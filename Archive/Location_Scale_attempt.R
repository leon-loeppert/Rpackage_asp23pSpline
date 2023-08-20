#location scale attempt

# Source Basis functions and PlotCurves functions: ----
source("./R/Create_Basis_Functions.R")
source("./R/Plot_Functions.R")

# Source HelperFunctions : ----
source("./R/Helper_Functions.R")

#----------------------
#log likelihood

log_likelihood <- function(y,mu,sigma) {
    n <- length(y)
    loss <- -n/2 * log(2*pi) - sum(log(sigma)) - 1/2 * sum(((y - mu) / sigma)^2)
    return(loss)
}

#derive log likelihood

derive_log_likelihood_for_mu <- function(y,mu,sigma) {
  
  res <- (y - mu)/(sigma^2)
  return(res)
}

derive_log_likelihood_for_sigma <- function(y,mu,sigma) {
  
  res <- ((y - mu)^2-sigma^2)/(sigma^2)
  return(res)
}

#----------------------
#beta hat calculation
#gamma

#coefficients

beta_hat_calculation <- function(Z,W,K,y,z) {
  
    e <- z
    
    beta_hat <- (solve(t(Z)%*%W%*%Z + lambda*K))%*%t(Z)%*%W%*%e
  
    return(beta_hat)
}


#############################
#############################

#yellow part --> mu

mu_optimization <- function(Z,weights, y, max_iterations,penalised_value) {

converged <- FALSE  

#initial calculate beta (OLS)
beta <- solve(t(Z)%*%Z)%*%t(Z)%*%y

#initial calculate mu
mu <- Z%*%beta
  
#initial calculate sigma
sigma <- exp(Z%*%weights)

i = 1
while (i < max_iterations && converged == FALSE) {
  
#score function
u <- derive_log_likelihood_for_mu(y,mu,sigma)

#iterative weights 
w <- u^2

#iterative working variable
z <-  mu + u^(-1)

#weighted matrix
W <- diag(c(w))

#smoothing parameter
lambda <- penalised_value

#number of covariates
Q <- 1

# First difference (order 1) matrix of size d
D <- diffmatrix(k = d, order = 1) 

#penalty matrix K 
K <- t(D)%*%D 

#calculate beta_hat using PWLS 
beta <- beta_hat_calculation(Z,W,K,y,z)

#mu recalculate
mu_new <- Z%*%beta

#check if the global deviance has converged
n <- length(mu_new) #or data$y
if((-2)*log_likelihood(y,mu, sigma) == -2*log_likelihood(y,mu_new,sigma)){
  converged <- TRUE
} else {
  converged <- FALSE
}

mu <- mu_new

i <- i + 1

}
  
  return(mu)
  
}

#----------------------

#blue part --> sigma

sigma_optimization <- function(Z,weights, y, max_iterations,penalized_value,mu_res) {
  
  converged <- FALSE  
  
  #mu from the calculations before
  #mu_res
  
  #initial calculate sigma
  sigma <- exp(Z%*%weights)
  
  i = 1
  while (i < max_iterations && converged == FALSE) {
    
    #score function
    u <- derive_log_likelihood_for_sigma(y,mu_res,sigma)
    
    #iterative weights 
    w <- u^2
    
    #iterative working variable
    z <- log(sigma) + u^(-1)
    
    #weighted matrix
    W <- diag(c(w))
    
    #smoothing parameter
    lambda <- penalised_value
    
    #number of covariates
    Q <- 1
    
    #difference matrix of order d
    D <- diffmatrix(k = d, order = 1)
    
    #penalty matrix K 
    K <- t(D)%*%D 
    
    #calculate beta_hat using PWLS 
    gamma_hat <- beta_hat_calculation(Z,W,K,y,z)
    
    #mu recalculate
    sigma_new <- exp(Z%*%gamma_hat)
    
    #check if the global deviance has converged
    if((-2)*log_likelihood(y,mu_res, sigma) == -2*log_likelihood(y,mu_res,sigma_new)){
      converged <- TRUE
    } else {
      converged <- FALSE
    }
    
    sigma <- sigma_new
    
    i <- i + 1
    
  }
  
  return(sigma)
  
}

#############################


data <- simulate_data(222)
z <- data$x 
y <- data$y


# Initialization: ----
a <- min(z) # left border; recommended to set min(z)
b <- max(z) # right border; recommended to set max(z)
m <- 10 # number of knots 
l <- 6 # degree of the Basis Functions
d <- m + l - 1
knots <- CreateKnots(a, b, m, equidistant = TRUE)

#----------------------
PlotData(data)
#---------------------- 

Z <- CreateBasis(z, a, b, m, l)


weights <- solve(t(Z)%*%Z)%*%t(Z)%*%y

max_iterations <- 50

penalised_value <- 20

#----------------------



mu_res <- mu_optimization(Z,weights, y, max_iterations,penalised_value)

mu_data <- data.frame(x = data$x, y = mu_res)

ggplot(data = data, aes(x = x, y = y)) +
  geom_point() +
  xlab("index") +
  ylab("mu value") +
  #labs(color = "Basis Function") +
  ggtitle(paste("Data to approximate by splines")) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5)) +
  geom_line(data = mu_data, aes(x = x, y = y), colour = "red", linewidth = 1.2)

sigma_res <- sigma_optimization(Z,weights, y, max_iterations,penalized_value,mu_res)

conf_data <- data.frame(x = c(data$x,rev(data$x)), y = c(mu_res-1.96*sigma_res,rev(mu_res+1.96*sigma_res)))

plot(conf_data)
plot(sigma_res)

ggplot(data = data, aes(x = x, y = y)) +
  geom_point() +
  xlab("index") +
  ylab("mu value") +
  #labs(color = "Basis Function") +
  ggtitle(paste("Data to approximate by splines")) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5)) +
  geom_line(data = mu_data, aes(x = x, y = y), colour = "red", linewidth = 1.2) +
  geom_polygon(data = conf_data, aes(x = x, y = y), fill = "lightblue",alpha=0.3) 
#@line type dotted upper interval and lower geom_line()

#---------------------- comparison to lmls
ggplot(data = data, aes(x = x, y = y)) +
  geom_point() +
  xlab("index") +
  ylab("mu value") +
  #labs(color = "Basis Function") +
  ggtitle(paste("Data to approximate by splines")) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5)) +
  geom_line(data = mu_data, aes(x = x, y = y), colour = "red", linewidth = 1.2) +
  geom_polygon(data = conf_data, aes(x = x, y = y), fill = "lightblue",alpha=0.3) +
  geom_line(data = plot_spline, aes(x = z, y = f), colour = "pink", linewidth = 2) +
  geom_line(data = plot_penalized, aes(x=z, y =f_2), colour = "orange", linewidth = 2)


#############################


#mu_hat und sigma_hat have to be initialised by OLS
#ßeta_hat und gamma_hat by PLS (Penalised Least Squares)

#mu_hat is updated, while sigma_hat is constant
#determine the values for the score function (log-likelihood of normal)
#--> log-likelihood nach mu ableiten -->  D() funktion?
#der normal distribution

#resul u_mu
#--> iterative weights w_mu = u_mu^2
#--> iterative working variable z_mu = mu + u_mu^-1

#--> beta_hat --> updated via Penalised Weighted Least Squares (PWLS)



#beta_hat = (solve(t(Z)%*%W_mu%*%Z + lambda_mu%*%K_mu))%*%t(Z)%*%W_mu%*%e_mu

#W = diag(w_mu)
#lambda_mu = smoothing parameter
#k_mu = penalty matrix



