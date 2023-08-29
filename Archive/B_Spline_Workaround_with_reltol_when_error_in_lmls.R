B_model <- 
  tryCatch({
    lmls(location = y ~ . -1, scale = scale_formula, data = regdata)
  }, error = function(e) {
    reltol <- 0
    reltol_steps <- 0.005
    max_reltol <- 0.8
    while (reltol <= max_reltol) {
      reltol <- reltol + reltol_steps
      tryCatch({
        B_model <- lmls(location = y ~ . - 1, scale = scale_formula, data = regdata, reltol = reltol)
        cat(reltol)
      }, error = function(e) {}
      )
      if(class(B_model) == "lmls") {break}
    }
    if(reltol > max_reltol) {
      #stop("lmls package had problems calculating the weights.")
    }
    
    return(B_model)
  } 
  )