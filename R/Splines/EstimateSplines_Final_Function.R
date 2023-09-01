#######################################
# B- and P-Spline estimation function
# Final function for the user
#######################################

source("./R/Splines/B/EstimateBSpline.R")
source("./R/Splines/P/EstimatePSpline.R")
source("./R/Splines/Class_SplineEstimation.R")

#' EstimateSplines
#'
#' The summary function returns an output on the console which gives an overview over the 
#' object created by the SplineEstimation.
#'
#' @param x The data x-values 
#' @param y The data y-values
#' @param lower Lower bound of basis functions (default = min(x))
#' @param upper Upper bound of basis functions (default = max(x))
#' @param knots Number of knots (default = 40)
#' @param degree Degree of the basis functions (default = 3)
#' @param spline_type Type of the Spline, B- or P-Spline (default = "P")
#' @param init_method The inital method which is used when the P-Spline is estimated ("lmls", "ols", "sample_statistics" (mean and sd), "estimation_result" from previous estimations)
#' @param estimation_result When "estimation_result" is used as the initialization method, the object from the previous needs to be given.
#' 
#' @return 
#' An object is returned, which includes all infos about the estimated spline.
#' 
#' @examples
#' EstimateSplines(z, y, knots = m, degree = l, spline_type = "B")
EstimateSplines <-
  function(x,
           y,
           lower = min(x), # Lower bound of basis functions
           upper = max(x), # Upper bound of basis functions
           knots = 40, # Number of knots
           degree = 3, # degree of basis function
           quantile_based = FALSE, # If FALSE, equidistant knots are created
           spline_type = "P", # "B" or "P"-Spline
           init_method = "lmls", # Only for P-Spline: "lmls", "ols", "sample_statistics" (mean and sd), and "estimation_result" from previous estimations (e.g. B-Spline)
           estimation_result = NULL, # does only have to be specified if init_method == "estimation_result"
           
           # Controls that do not have to be changed and are working well on default:
           outer_tol = 1e-5,
           mu_tol = 1e-5,
           sigma_tol = 1e-5,
           maxit_outer = 25,
           maxit_inner_mu = 80,
           maxit_inner_sigma = 80,
           lambda_criterion = "GAIC",
           max_lambda_mu = 20,
           max_lambda_sigma = 1e8,
           lambda_optim_step = 2,
           trace = TRUE,
           simstudy = FALSE,
           Z_to_env = TRUE,
           order_penalty_matrix = 2) {

    # Backup initial number of knots (in case it gets reduced)
    m_init <- knots
    # To be consistent with all other scripts, rename variables to shorter book notation
    m <- knots
    l <- degree
    a <- lower
    b <- upper
    z <- x
    
    # Input validation
    if (length(x) != length(y)) {
      stop("Lengths of x and y differ.")
    }
    if (length(x) < 100 & simstudy == FALSE) {
      warning("It is recommended to use more than 100 observations.")
    }
    if (!(init_method %in% c("lmls", "ols", "sample_statistics", "estimation_result"))) {
      stop(
        "\"init_method\" must be one of \"lmls\", \"ols\",
           \"sample_statistics\" or \"estimation_result\".."
      )
    }
    if (lambda_optim_step < 0.1) {
      stop("\"lambda_optim_step\" must larger than 0.1.")
    }
    
    # Creation of basis matrix depending on init_method ----
    if (init_method == "estimation_result") {
      if (is.null(estimation_result)) {
        stop(
          "When \"estimation_result\" is choosen as initialization method, an estimation_result has to be provided."
        )
      }
      Z <<- estimation_result$basis_matrix$Z
    } else {
      if (!is.null(estimation_result)) {
        warning(
          "Since initialization method is not \"estimation_result\", the \"estimation_result\" input will be ignored."
        )
      }
      Z <<- CreateBasis(z, a, b, m, l,
                        quantile_based = quantile_based)
    }
    
    # Backup of Z in case number of knots m gets reduced
    if (Z_to_env) {
      Z_init <- Z
    }
    
    # Calculation of B-Spline: ----
    if (spline_type == "B") {
      estimation <-
        tryCatch(
          EstimateBSpline(Z, y),
          error = function(e) {
            # When facing error or warning (especially no convergence) => reduce number of knots by 1
            while (m > 1) {
              m <- m - 1
              Z <<- CreateBasis(z, a, b, m, l,
                                quantile_based = quantile_based)
              tryCatch({
                estimation <- EstimateBSpline(Z, y)
                break # if no error or warning, loop will break here and return estimation output
              },
              error = function(e) {
              }, # also catch error and warning in while loop re-estimation
              warning = function(w) {
              })
              # end here if no break is reached => next 'while' iteration => m will be further reduced
            }
            return(estimation) # end here is break in the above while loop is reached => estimation will be returned
          },
          # same procedure for warnings:
          warning = function(w) {
            while (m > 1) {
              m <- m - 1
              Z <<- CreateBasis(z, a, b, m, l,
                                quantile_based = quantile_based)
              tryCatch({
                estimation <- EstimateBSpline(Z, y)
                break # if no error or warning, loop will break here and return estimation output
              },
              error = function(e) {
              }, # also catch error and warning in while loop re-estimation
              warning = function(w) {
              })
              # end here if no break is reached => next 'while' iteration => m will be further reduced
            }
            return(estimation) # end here is break in the above while loop is reached => estimation will be returned
          }
        )
    
      # Calculation of P-Spline: ----
    } else if (spline_type == "P") {
      estimation <-
        tryCatch({
          EstimatePSpline(
            Z = Z,
            y = y,
            init_method = init_method,
            estimation_result = estimation_result,
            outer_tol = outer_tol,
            mu_tol = mu_tol,
            sigma_tol = sigma_tol,
            maxit_outer = maxit_outer,
            maxit_inner_mu = maxit_inner_mu,
            maxit_inner_sigma = maxit_inner_sigma,
            lambda_criterion = lambda_criterion,
            max_lambda_mu = max_lambda_mu,
            max_lambda_sigma = max_lambda_sigma,
            lambda_optim_step = lambda_optim_step,
            trace = trace,
            order_penalty_matrix = order_penalty_matrix
          )
        },
        error = function(e) {
          # When facing numerical computation error: reduce number of knots by 1, recalculate Z and re-estimate P-Spline
          # Only catch error, not warnings, since many warnings are implemented our functions (see input validation!)
          while (m > 2) {
            m <- m - 1
            Z <<- CreateBasis(z, a, b, m, l,
                              quantile_based = quantile_based)
            tryCatch({
              estimation <-
                EstimatePSpline(
                  Z = Z,
                  y = y,
                  init_method = init_method,
                  estimation_result = estimation_result,
                  outer_tol = outer_tol,
                  mu_tol = mu_tol,
                  sigma_tol = sigma_tol,
                  maxit_outer = maxit_outer,
                  maxit_inner_mu = maxit_inner_mu,
                  maxit_inner_sigma = maxit_inner_sigma,
                  lambda_criterion = lambda_criterion,
                  max_lambda_mu = max_lambda_mu,
                  max_lambda_sigma = max_lambda_sigma,
                  lambda_optim_step = lambda_optim_step,
                  trace = trace,
                  order_penalty_matrix = order_penalty_matrix
                )
              break # if no error or warning, loop will break here and return estimation output
            },
            # also catch error and warning in while loop re-estimation
            error = function(e) {},
            warning = function(w) {}
            )
            # end here if no break is reached => next 'while' iteration => m will be further reduced
          }
          return(estimation) # if break is reached, i.e. estimation successful, return estimation result
        })
    } else {
      stop(
        "\"spline_type\" type must be one of \"P\" or \"B\" which stands for \"P-Spline\" or \"B-Spline\" respectively."
      )
    }
    
    # Final assurance if estimation was successful
    if (class(estimation) != "SplineEstimation") {
      stop("Error in P-Spline estimation. Number of observations probably too low.")
    } else {
      # If yes and number of m was reduced, send out warning that informs the user about this fact.
      m <- estimation$basis_matrix$knots$m
      if (m_init != m) {
        warning_text <-
          paste0(
            "The inital number of knots m = ", m_init,
            " was too large and led to numerical problems ",
            "It was automatically reduced to m = ", m,
            " knots and the Z-matrix was recalculated. "
          )
        # If number of knots was reduced and specified by user,
        # new and old Z-matrices can be assigned to global environment
        if (Z_to_env) {
          warning_text <-
            paste0(
              warning_text,
              "You can access the initial and adjusted Z-matrices in the global environment."
            )
          assign("Z", Z, envir = globalenv())
          assign("Z_init", Z_init, envir = globalenv())
          
        } else {
          warning_text <-
            paste0(warning_text,
                   "You can access it in the estimation output.")
        }
        warning(warning_text)
        estimation$algorithm$init_knots <- m_init
      }
    }
    return(estimation)
  }
