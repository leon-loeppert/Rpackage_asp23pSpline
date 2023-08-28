# Create a prediction for Spline
PredictSpline <-
  function(estimation = NULL, parameter = "location") {
    
    if(parameter == "location") {
      weighted_Z <- estimation$weighted_basis$location
      prediction <- estimation$fitted$location
    } else if(parameter == "scale") {
      weighted_Z <- estimation$weighted_basis$scale
      prediction <- estimation$fitted$scale
    } else {
      stop("Parameter must be either location or scale.")
    }
    
    attr(prediction, "type") <- attributes(estimation)$type
    
    return(prediction)
  }
