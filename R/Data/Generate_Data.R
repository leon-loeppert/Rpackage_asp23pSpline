##################################
# Generate random data
##################################

#' Generate Data
#'
#' Creates a dataframe dependend on a predefined function and randomly created parameters.
#'
#' @description
#' The pre-defined function 
#' \eqn{y = a*x* \sin{b*x}+c*x + d + + rand(n, \sd = (e * \sin{f * x})^2 + g + (h)*(x-i)^2)}
#' will be filled with the randomly generated parameters and based on this 
#' the data will be generated.
#' 
#' @param n Number of how many x values should be created if not randomly
#' @param randomness Boolean if the x values should be randomly created (default = TRUE), if FALSE then n should be given
#' @param x Vector of x values, if they exist they can be entered here (default = NULL) 
#' @param min Number which defines the lower boundary of the interval of the generated x values
#' @param max Number which defines the lower boundary of the interval of the generated x values
#' @param param_list List which must include the parameters a to i
#' @param ordered Boolean if the returned data should be ordered by the x-values (default = FALSE)
#' @param dgp_sd_only Boolean if the creating data should be based on the predefined function with the standard deviation (FALSE) or just the standard deviation (TRUE) (default = FALSE)
#' @return Data frame of the created data
#' @examples
#' GenerateDate(min = 0, max = 25, randomness = FALSE, n = 500)
GenerateData <- function(n = NULL, randomness = TRUE, x = NULL, 
                         min = 0, max = 25, param_list = NULL,
                         ordered = FALSE, dgp_sd_only = FALSE) {

  # Note: You can either give out random x and y 
  # or you can pass a x-vector and generate random data 
  # or the corresponding function values from the DGP

  # Validate input
  if(is.null(x)){ 
    if(is.null(n)) {
      stop("Arguments \"n\" or \"x\" are missing, with no default.") # case: neither n nor x provided
    } else {
      if(randomness) {
        x <- runif(n, min, max) # case: only n provided + randomness => random generation of x from the uniform
      } else {
        x <- seq(min, max, length.out = n) # case: only n provided + no randomness => even sequence of x created 
      }
    }
  }  else { # if only x provided and n not, then the x-vector is taken as it is
    if(!is.null(n)){
      warning("n is ignored, when a vector for x is provided.") # both n and x provided => x is taken and n ignored
      n <- length(x)
    }
  }


  
  # Generate Parameters (if not provided)
  if(is.null(param_list)) {
    param_list <- GenerateParameter()
  }
  
  list2env(param_list, environment())
  
  rand <- function(n, sd) {
    if(!randomness) {
      return(0)
    } else if (randomness) {
      rand <- rnorm(n = n, sd = sd)
      return(rand)
    }
  }
  
  # Definie DGP
  if(!dgp_sd_only){
    y <-
      a * x * sin(b * x) + c * x + d + 
      rand(n, sd = (e * sin(f * x)) ^ 2 + g + (h) * (x - i) ^ 2) 
  } else(
    # In case you want to generate sd of error term function 
    # (for comparison with estimated sigma or to calculate tolerance interval)
    y <- (e * sin(f * x)) ^ 2 + g + (h) * (x - i) ^ 2
  )
  
  # Dataframe generation
  data <- data.frame(x = x, y = y)
  
  # Order data
  if(ordered) {
    data <- data[order(data$x), ]
    rownames(data) <- 1:n
  }

  attr(data, "DGP_parameters") <- param_list
  
  return(data)
}

################################################
# Generate parameters for the data generation
################################################

#' Generate Parameter
#'
#' The function returns a list of randomly generated parameters for the
#' parameters needed in the pre-defined function.
#'
#' @description
#' Parameters will be randomly (in an defined interval) generated for the function
#' \eqn{y = a*x* \sin{b*x}+c*x + d + + rand(n, \sd = (e * \sin{f * x})^2 + g + (h)*(x-i)^2)}.
#' 
#' @return a list of the randomly generated parameters a to i
GenerateParameter <- function(){
  
  #function underlying the data generation
  #a*x*sin(b*x) + c*x + d + rand(n, sd = (e * sin(f * x))^2 + g + h * (x-i)^2)
  
  #random generation of the parameters needed in the function
  #within defined intervals
  param_list <-
    list(
      a = runif(1, min = 1, max = 2),
      b = runif(1, min = -0.5, max = 0.5),
      c = runif(1, min = -1, max = 1),
      d = runif(1, min = -5, max = 5),
      e = runif(1, min = 0, max = 3),
      f = runif(1, min = 0, max = 0.2), 
      g = runif(1, min = 5, max = 20), 
      h = runif(1, min = 0.01, max = 0.05),
      i = runif(1, min = 0, max = 30)
    )
  
  
  return(param_list)
  
}


