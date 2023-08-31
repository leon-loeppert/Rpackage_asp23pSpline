########################
# Generate random data
########################

#' Generate Data
#'
#' Creates a data frame dependend on a predefined function (data generating process) and randomly created parameters in predefined intervals.#'
#' @description
#' The pre-defined function 
#' \eqn{y = a*x* \sin{b*x}+c*x + d + + rand(n, \sd = (e * \sin{f * x})^2 + g + (h)*(x-i)^2)}
#' will be filled with the randomly generated parameters and based on this 
#' the data will be generated.
#' #' Note: You can either let you give out random x and y 
#' or you can pass a x-vector and generate random data for y
#' or the corresponding function values from the DGP without randomness.
#' 
#' @param n Specifies how many data points should be created if no x-vector is given.
#' @param randomness Boolean if x and y should have random dispersion (default = TRUE), 
#' if FALSE equidistant x-values will be created in the specified interval together with the exact function values of the underlying DGP.
#' @param x vector of predefined x values. Only random values for y will be generated (default = NULL). 
#' @param min Number which defines the lower boundary of the interval of the generated x values.
#' @param max Number which defines the upper boundary of the interval of the generated x values.
#' @param param_list List which must include the parameters 'a' to 'i'. If not specified, values are generated at random.
#' @param ordered Boolean if the returned data should be ordered by the x-values (default = FALSE).
#' @param dgp_error_sd_only Boolean if the created data should be based on the scale function only (default = FALSE).
#' @return Data frame of the created data.

#' @examples
#' GenerateDate(min = 0, max = 25, randomness = FALSE, n = 500)
GenerateData <- function(n = NULL,
                         randomness = TRUE,
                         x = NULL,
                         min = 0,
                         max = 25,
                         param_list = NULL,
                         ordered = FALSE,
                         dgp_error_sd_only = FALSE) {

  # If no x vector is provided, create x either at random or in an equidistant sequence within interval ----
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
  } else { # if only x provided and n not, then the x-vector is taken as it is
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
  
  # Depending on 'randomness' input, the additional random part is either data 
  # that is randomly drawn from the normal distribution
  # with mean = 0 and sd = defined function (see below),
  # or equal to zero
  random_part <- function(n, sd) {
    if (!randomness) {
      return(0)
    } else if (randomness) {
      random_part <- rnorm(n = n, mean = 0, sd = sd)
      return(random_part)
    }
  }
  
  # Definie DGP (data generating process)
  if (!dgp_error_sd_only) {
    y <-
      a * x * sin(b * x) + c * x + d +
      random_part(n, sd = (e * sin(f * x)) ^ 2 + g + (h) * (x - i) ^ 2)
  } else
    (
      # In case you want to generate function values from the DGP of sd of error term
      # (for comparison of estimated sigma with their real underlying function 
      # or to calculate tolerance interval around real function values)
      y <- (e * sin(f * x)) ^ 2 + g + (h) * (x - i) ^ 2
    )
  
  # Generate data frame
  data <- data.frame(x = x, y = y)
  
  # Order data (if desired)
  if(ordered) {
    data <- data[order(data$x), ]
    rownames(data) <- 1:n
  }
  
  # Add DGP parameters as an attribute to data frame
  attr(data, "DGP_parameters") <- param_list
  
  return(data)
}


###############################################
# Generate parameters for the data generation
###############################################

#' Generate Parameter
#'
#' The function returns a list of randomly generated parameters from the uniform distribution in predefined ranges.
#' These are needed as an input for the data generating process (GenerateData() function).
#'
#' @description
#' Parameters will be randomly (in an defined interval) generated for the function
#' 
#' @return a list of the randomly generated parameters a to i
#' 
GenerateParameter <- function() {
  # Data generating process:
  # a*x*sin(b*x) + c*x + d
  # + random_part(n, sd = (e * sin(f * x))^2 + g + h * (x-i)^2)
  
  # random generation of the parameters needed in the DGP
  # within predefined intervals
  param_list <-
    list(
      a = runif(1, min = 0.5, max = 1.5),
      b = runif(1, min = 0.1, max = 0.5),
      c = runif(1, min = -1, max = 1),
      d = runif(1, min = -10, max = 30),
      e = runif(1, min = 0, max = 3),
      f = runif(1, min = 0, max = 0.2),
      g = runif(1, min = 5, max = 20),
      h = runif(1, min = 0.01, max = 0.05),
      i = runif(1, min = 0, max = 30)
    )
  
  return(param_list)
}
