#location scale attempt

# Source Basis functions and PlotCurves functions: ----
source("./Create_Basis_Functions.R")
source("./Plot_Functions.R")

# Source HelperFunctions : ----
source("./Helper_Functions.R")

#----------------------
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

beta_hat_calculation <- function(Z,W,K,y,z,beta) {
  
    e <- z - Z%*%beta
    
    beta_hat <- (solve(t(Z)%*%W%*%Z + lambda%*%K))%*%t(Z)%*%W%*%e
  
    return(beta_hat)
}

#----------------------
#gamma hat calculation

gamma_hat_calculation <- function(Z,W,K,z,beta,lambda) {
  
  e <- z - Z%*%beta
  
  gamma_hat <- (solve(t(Z)%*%W%*%Z + lambda%*%K))%*%t(Z)%*%W%*%e
  
  return(gamma_hat)
}

#############################
#############################

#yellow part --> mu

mu_optimization <- function(Z,weights, max_iterations,penalised_value) {

converged <- FALSE  

#initial calculate beta 
beta <- solve(t(Z)%*%Z)%*%t(Z)%*%y

#initial calculate mu
mu <- Z%*%beta
  
#initial calculate sigma
sigma <- exp(Z%*%weights)

while (i < max_iterations && converged == FALSE) {
  
#score function
#@ derive the log likelihood und einsetzten jedes mal
  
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

#difference matrix of order d
D <- dfm(d) 

#penalty matrix K 
K <- t(D)%*%D 

#calculate beta_hat using PWLS 
beta_hat <- beta_hat_calculation(Z,W,K,y,z,beta)

#mu recalculate
mu_new <- Z%*%beta_hat

#check if the global deviance has converged
n <- length(mu_new) #or data$y
if((-2)*log_likelihood(n,mu, sigma) == -2*log_likelihood(n,mu_new,sigma)){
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

sigma_optimization <- function(Z,beta,weights, max_iterations,mu_res) {
  
  converged <- FALSE  
  
  #mu from the calculations before
  mu_res
  
  #initial calculate sigma
  sigma <- exp(Z%*%weights)
  
  while (i < max_iterations && converged = FALSE) {
    
    #score function
    #@ ableiten nach sigma appendix
    u <- derive_log_likelihood_for_sigma(y,mu_res,sigma)
    
    #iterative weights 
    w <- u^2
    
    #iterative working variable
    z <-  log(sigma) + u^(-1)
    
    #weighted matrix
    W <- diag(w)
    
    #smoothing parameter
    lambda <- penalised_value
    
    #number of covariates
    Q <- 1
    
    #difference matrix of order d
    D <- dfm(d) 
    
    #penalty matrix K 
    K <- t(D)%*%D 
    
    #calculate beta_hat using PWLS 
    gamma_hat <- gamma_hat_calculation(Z,W,K,z,beta,lambda)
    
    #mu recalculate
    sigma_new <- exp(Z%*%gamma_hat)
    
    #check if the global deviance has converged
    n <- length(sigma_new) #or data$y
    if((-2)*log_likelihood(n,mu_res, sigma) == -2*log_likelihood(n,mu_res,sigma_new)){
      converged <- TRUE
    } else {
      converged <- FALSE
    }
    
    sigma <- sigma_new
    
    i <- i + 1
    
  }
  
  return(mu)
  
}

#############################


data <- simulate_data(222)
z <- data$x 
y <- data$y
PlotData(data)

# Initialization: ----
a <- min(z) # left border; recommended to set min(z)
b <- max(z) # right border; recommended to set max(z)
m <- 5 # number of knots 
l <- 3 # degree of the Basis Functions
d <- m + l - 1
knots <- CreateKnots(a, b, m, equidistant = TRUE)

Z <- CreateBasis(z, a, b, m, l)
weights <- solve(t(Z)%*%Z)%*%t(Z)%*%y

max_iterations <- 50

penalised_value <- 3

#----------------------



mu_res <- mu_optimization(Z,weights,max_iterations,penalised_value)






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



