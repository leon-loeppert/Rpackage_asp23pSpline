#' Generate Data
#'
#' Creates a dataframe dependend on a predefined function.
#'
#' @description
#' expression(y = a*x*sin(b*x)+c*x + d + + rand(n, sd = (e * sin(f * x))^2 + g + (h)*(x-i)^2))
#' 
#' @param param_list must include parameters a to i
#' 
#' #@ hier irgendwie mit LaTex oder so die Formel zeigen, die unsere Daten generiert.
#' #@ irgendwie auch erklären, dass wenn param_list nicht spezifizert wird, unsere Funktion a-i selbstständig generiert aus ranges blabla
#' @return data frame
#' @examples


GenerateData <- function(n = NULL, randomness = TRUE, x = NULL, min = 0, max = 25, param_list = NULL) {
  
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
  
  if(is.null(x)){
    if(is.null(n)) {
      stop("Argument \"n\" is missing, with no default")
    }
    if(randomness){
      x <- seq(min, max, length.out = n)
    } else{
      stop("Please provide x-vector.")
    } 
  } else {
      if(randomness){
        x <- x
        n <- length(x)
    } else {
        x <- seq(min(x), max(x), by = 0.001)
        n <- length(x)
    }
  }
  
  y <-
    a * x * sin(b * x) + c * x + d + 
    rand(n, sd = (e * sin(f * x)) ^ 2 + g + (h) * (x - i) ^ 2)
  
  # dataaframe
  data <- data.frame(x = x, y = y)
  data <- data[sample(nrow(data), size = n, replace = F),]
  data <- data[order(data$x), ]
  rownames(data) <- seq_along(data$x)
  
  attr(data, "parameters") <- param_list
  
  return(data)
}


GenerateParameter <- function(){
  
  
  #a*x*sin(b*x) + c*x + d 
  #+ rand(n, sd = (e * sin(f * x))^2 + g + h * (x-i)^2)
  
  param_list <-
    list(
      a = runif(1, min = 1, max = 2),
      b = runif(1, min = -0.5, max = 0.5),
      c = runif(1, min = -1, max = 1),
      d = runif(1, min = -5, max = 5),
      e = runif(1, min = 0, max = 2),
      f = runif(1, min = 0, max = 1),
      g = runif(1, min = 5, max = 20), # hab ich angepasst für etwas mehr Grundstreuung in den Daten
      h = runif(1, min = 0.01, max = 0.05),
      i = runif(1, min = 0, max = 30)
    )
  
  
  return(param_list)
  
}


