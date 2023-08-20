#' Simulate Data
#'
#' Creates a dataframe dependend on a predefined function.
#'
#' @param func the number of the choosen function
#' @param size the amount of the datapoints
#' @return data frame
#' @examples

#@ WICHTIG: zusammengesetzte Funktionen müssen so konstruiert sein, dass sie an ihren cuttof points differenzierbar sind
#@ d.h. keine Sprünge! Das betrifft vor allem Funktionen 6,7 und 8. Das fällt in den Punkten nicht auf, aber in den Funktionswerten sieht man das.
#@ 2 musste ich raushauen. hat nur Probleme gemacht. 6,7,8 wsl auch...

#@ Hab hier alles angepasst auf den aktuellen Stand. 

GenerateData <- function(func, n = NULL, randomness = TRUE, x = NULL, min = 0, max = 25) {
  
  rand <- function(n, sd, randomness) {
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
  } 
  else {
    if(randomness){
      x <- x
      n <- length(x)
    } else {
      x <- seq(min(x), max(x), by = 0.001)
      n <- length(x)
    }
    
  }
  
  
  # Function 1
  if (func == 1) {
    y <- sin(0.4 * x) + 0.2 * x + rand(n, sd = 1, randomness)
  }
  
  # Function 2
  if (func == 2) {
    y <- 12 * sin(0.15 * x) + 0.3 * x + rand(n, sd = 2 + sin(max/10*sqrt(x))^2, randomness)
  }
  
  # Function 3
  if (func == 3) {
    y <- 10 * cos(0.3 * x) + 34 + rand(n, sd = sin(0.2 * x) + 2, randomness)
  }
  
  # Function 4
  if (func == 4) {
    y <- -0.02 * x ^ 2 + 40 * sin(0.2 * x) + 0.2 * x +
         rand(n, sd = sin(0.6 * x) + 20, randomness)
  }
  
  # Function 5
  else if (func == 5) {
    y <- cos(0.4 * x) + rand(n, sd = 0.1 * x, randomness)
  }
  
  # Dataframe
  dat <- data.frame(x = x, y = y)
  dat <- dat[sample(nrow(dat), size = n, replace = F), ]
  dat <- dat[order(dat$x),]
  rownames(dat) <- seq_along(dat$x)
  
  return(dat)
}


#@ Inwiefern ist die Vergleichbarkeit mehr gegeben bei einer Funktion mit austauschbaren 
# Parametern, als bei unterschiedlichen Daten?
