#location scale attempt

# Source Basis functions and PlotCurves functions: ----
source("./Create_Basis_Functions.R")
source("./Plot_Functions.R")

# Source HelperFunctions : ----
source("./Helper_Functions.R")


data <- simulate_data(222)
z <- data$x 
y <- data$y
PlotData(data)

# Initialization: ----
a <- min(z) # left border; recommended to set min(z)
b <- max(z) # right border; recommended to set max(z)
m <- 30 # number of knots 
l <- 8 # degree of the Basis Functions
d <- m + l - 1
knots <- CreateKnots(a, b, m, equidistant = TRUE)

Z <- CreateBasis(z, a, b, m, l)
weights <- solve(t(Z)%*%Z)%*%t(Z)%*%y

#@ was ist hier eigentlich Z_q und gamma_q
#das sind verschiedene Matrizen oder?

#----------------------

sigma_calculation <- function(list_comps_sigma,Q) {
  
  summe <- 0
  
  for(q in Q) {
    summe <- summe + list_comps_sigma[[q]]%*%list_comps_sigma[[q+Q]]
  }
  
  return_sigma <- exp(summe)
  return(return_sigma)
}

list_comps_sigma <- list(Z,weights)

#dim(list_comps_sigma[[1]])
#dim(list_comps_sigma[[2]])

sigma_calculation(list_comps_sigma,length(list_comps_sigma)/2)

#----------------------

mu_calculation <- function(list_comps_mu,Q) {
  
  summe <- 0
  
  for(q in Q) {
    summe <- summe + list_comps_mu[[q]]%*%list_comps_mu[[q+Q]]
  }
  
  return_mu <- summe
  return(return_mu)
}

list_comps_mu <- list(Z,beta)

mu_calculation(list_comps_mu,length(list_comps_mu)/2)

#@ was ist hier beta?
#----------------------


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

Q <- 1

#?? 
beta_hat_calculation <- function(Z,W,K,Q,z) {
  
  
    
  for (i in T) {
    
    e <- z - mu_calculation(list(Z,beta),Q)
      
    (solve(t(Z)%*%W%*%Z + lambda%*%K))%*%t(Z)%*%W%*%e
  }
  
  
}

#beta_hat = (solve(t(Z)%*%W_mu%*%Z + lambda_mu%*%K_mu))%*%t(Z)%*%W_mu%*%e_mu

#W = diag(w_mu)
#lambda_mu = smoothing parameter
#k_mu = penalty matrix



