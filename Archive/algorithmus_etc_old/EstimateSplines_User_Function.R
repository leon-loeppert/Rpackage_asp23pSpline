#######################################
# B- and P-Spline estimation function
# Final function for the user
#######################################

#' Estimating B- and P-Spline models for location and scale
#'
#' @description
#' Estimates a Gaussian Location-Scale Regression model for a normally distributed response variable
#' and one covariate based on the implementation of B-Splines and P-Splines. The model assumed in the fitting process is as follows:
#' \deqn{y_i \overset{iid}{\sim} N(\bold{x_i'\beta},\text{ }\exp(\bold{z_i'\gamma})^2)}
#' @details 
#' The scope of the function includes the calculation of basis functions and the corresponding basis matrix \eqn{\bold{Z}} based on the input arguments.
#' For B-Splines the estimation is performed via the algorithm of the \emph{lmls}-package from Riebl, H. (2022). 
#' However, the estimation of P-Splines follows and extends the iteratively reweighted least squares optimization (RS-)algorithm of
#' Stasinopoulos et al. (2017).
#' After initialitation (e.g., OLS, WLS, sample statistics, ...) inside of outer iterations, 
#' two inner optimization iterations for the location \eqn{\mu} and the scale parameter \eqn{\sigma} take place, respectively.
#' The inner iterations are performed just like in the RS-algorithm of Stasinopoulos et al. (2017) via Fisher-Scoring while the other parameter is held constant.
#' After each inner iteration the optimization of the smoothness penalty parameter \eqn{\lambda} is performed based on a in-sample goodness of fit criterion (default: \emph{GAIC}).
#' The optimization algorithm stops when the global deviance between two outer iterations converges, i.e. the penalized maximum-likelihood estimates are found for 
#' \eqn{\bold{\beta}}, \eqn{\bold{\gamma}}, \eqn{\mu}, and \eqn{\sigma}. 
#' Note that \eqn{\sigma_i} is log-linked to the linear predictor \eqn{\bold{z_i'\gamma}}.
#' 
#' Possible numerical errors that come from an inadequate initial number of knots 
#' \code{m} (e.g., too few observations) are handled by an automatic reduction of knots until the calculations are numerically solveable.
#' 
#' The \code{EstimateSplines()} function is considered as the main function of this package.
#'
#' @param x vector of the explanatory variable 
#' @param y vector of the response variable
#' @param lower lower bound \code{a} of the estimation interval, respectively the interval of the basis functions (default = \code{min(x)}).
#' @param upper upper bound \code{b} of the estimation interval, respectively the interval of the basis functions (default = \code{max(x)}).
#' @param knots initial number of knots \code{m} for the basis functions (default = \code{30}).
#' Most of the time, when inconveniences in the output occur, the initial number of knots was set too high. To fix it, reduce and try again.
#' If they are set so high that even numerical errors occur (i.e., too few observations but too many knots), the algorithm lowers the value automatically and prints a warning.
#' @param degree degree of the basis functions \code{l} (default = \code{3}).
#' @param quantile_based logical. If \code{TRUE} quantile-based knots are computed, otherwise it uses equidistant knots (default).
#' @param spline_type one of \code{"B"} or \code{"P"}. Specifies whether to fit a B- or P-Spline model.
#' @param init_method one of \code{"lmls"} (default), \code{"ols"}, \code{"estimation_result"}, or \code{"sample_statistics"} (= mean and standard deviation). 
#' Specifies the initialization method for the P-Spline optimization algorithm \emph{(P-Spline only)}. 
#' The algorithm should converge to approximately the same values of \eqn{\hat{\mu}}, \eqn{\hat{\sigma}}, and the global deviance. However, the convergence speed might differ.
#' @param estimation_result object of class \code{SplineEstimation}. 
#' When \code{"estimation_result"} is used as \code{init_method}, 
#' the object from a previous estimation must be given, for example from a B-Spline fit \emph{(P-Spline only)}.
#' @param outer_tol absolute convergence tolerance for the global deviance in the outer iterations \emph{(P-Spline only)}.
#' @param mu_tol absolute convergence tolerance for the global deviance in the inner iterations on optimizing \eqn{\bold{\mu}} \emph{(P-Spline only)}.
#' @param sigma_tol absolute convergence tolerance for the global deviance in the inner iterations on optimizing \eqn{\bold{\sigma}} \emph{(P-Spline only)}.
#' @param maxit_outer maximum number of iterations for the outer loop (P-Spline only).
#' @param maxit_inner_mu maximum number of iterations for each of the inner \eqn{\bold{\mu}} optimization loops \emph{(P-Spline only)}.
#' @param maxit_inner_sigma maximum number of iterations for each of the inner \eqn{\bold{\sigma}} optimization loops \emph{(P-Spline only)}.
#' @param lambda_criterion one of \code{GAIC} (= Generalized Akaike Information Criterion) or \code{GCV} (= Generalized Cross Validation). 
#' Selects the target function that will be minimized in order to find an optimal value of the penalty parameters \eqn{\lambda} in the predictors for location and scale \emph{(P-Spline only)}.
#' @param init_lambda_mu initial value used to find optimal penalization parameter for \eqn{\bold{\mu}} in first outer iteration. 
#' In subsequent iterations the last optimal value will be used. Recommended to set relatively low (close to zero). You can also play around with this value when you are afraid that only a local minimum was found.
#' @param init_lambda_sigma initial value used to find optimal penalization parameter for \eqn{\bold{\sigma}} in first outer iteration. In subsequent iterations the last optimal value will be used \emph{(P-Spline only)}. 
#' Especially for scale it could speed up run time when starting with a higher value. You can also play around with this value when you are afraid that only a local minimum was found \emph{(P-Spline only)}.
#' @param trace logical. Should detailed information on the state of the optimization algorithm be printed to the console? \emph{(P-Spline only)}
#' @param order_penalty_matrix number that defines the order of the 
#' differences matrices \eqn{\bold{D}} used for the calculation of the penalty matrix \eqn{\bold{K}} in the additional smoothing term \emph{(P-Spline only)}.
#' @return A fitted model estimation output for location and scale stored as a list object of class \code{SplineEstimation}.
#' The object stores the following information:
#'  \itemize{
#'    \item \code{data}: contains the vectors of the explanatory variable and the response.
#'    \item \code{N}: number of observations.
#'    \item \code{basis_matrix}: list including the basis matrix \eqn{\bold{Z}}, its \code{degree},
#'    information about the \code{knots}, and the \code{number_of_functions}.
#'    \item \code{weighted_basis}: list of weighted basis matrices for location and scale (= linear predictor). 
#'    \item \code{weights}: list of weights for location (\eqn{\bold{\beta}}) and scale (\eqn{\bold{\gamma}}).
#'    \item \code{fitted}: list of fitted values for location (\eqn{\bold{\hat{\mu}}}) and scale (\eqn{\bold{\hat{\sigma}}}).
#'    \item \code{residuals}: vector of residuals of the response.
#'    \item \code{penalization_parameter}: estimated values of the smoothness 
#'    penalty parameters \eqn{\lambda} for location and scale as well as the penalty matrix \eqn{\bold{K}} \emph{(P-Spline only)}.
#'    \item \code{algorithm}: list with information about the optimization algorithm, 
#'    i.e., the \code{type}, \code{init_method}, and \code{estimation_method}. 
#'    For \emph{P-Splines only}: Information about the \code{lambda_criterion}, \code{iterations}, convergence such as the values of the P-Spline specific controls arguments.
#'    \item \code{goodness_of_fit}: list of information criteria \code{global_deviance, logLik, AIC},
#'    and \code{SBC} for the goodness of fit of the estimated model.
#'    \item \code{df}, \code{effective_df}: 
#'    list of the degrees of freedom for the fit and the residuals. 
#'    For P-Splines the effective degrees of freedom for the residuals are calculated as the trace of the smoother matrix \eqn{\bold{S}}.
#'    \item \code{vcov}: list of the variance-covariance matrices for the estimated weight parameters in the location and scale equation, respectively.
#'    \item \code{type}: character that tells if a B-Spline or P-Spline was estimated.
#'    }
#'  Most of the outputs are stored for both location and scale in this list.
#' @note 
#' The \code{SplineEstimation} object works with the following generic functions: 
#' \code{summary(), fitted(), coef(), residuals(), AIC(), logLik(), deviance()}
#' @references Riebl, H., (2022) Location-Scale Regression and the \emph{lmls} Package, CRAN
#' @references Stasinopoulos D. M., Rigby R.A., Heller G., Voudouris V., and De Bastiani F., (2017) Flexible Regression and Smoothing: Using GAMLSS in R, Chapman and Hall/CRC.
#' @examples 
#' library(asp23pSpline)
#' # Generating data
#' set.seed(9)
#' data <- GenerateData(n = 500, min = 0, max = 25)
#' # Estimation of B-Spline
#' modelB <- 
#'  EstimateSplines(
#'    x = data$x, y = data$y, 
#'    knots = 30, degree = 3,
#'    spline_type = "B",
#'    trace = FALSE
#'    )
#' summary(modelB)
#' plotB <- 
#'  PlotSplines(
#'    model1 = modelB,
#'    CI = TRUE, level = 0.95, 
#'    legend = TRUE
#'    )
#' plotB
#' # Estimation of P-Spline
#' modelP <-
#'  EstimateSplines(
#'    x = data$x, y = data$y, 
#'    knots = 30, degree = 3,
#'    spline_type = "P",
#'    lambda_criterion = "GAIC",
#'    trace = FALSE
#'  ) 
#' summary(modelP)
#' plotP <- 
#'  PlotSplines(
#'    model1 = modelP, 
#'    CI = TRUE, 
#'    level = 0.95, 
#'    legend = TRUE
#'    )
#' plotP
#' @import lmls
#' @export EstimateSplines
EstimateSplines <-
  function(x,
           y,
           lower = min(x), # Lower bound of basis functions
           upper = max(x), # Upper bound of basis functions
           knots = 30, # number of knots
           degree = 3, # degree of basis function
           quantile_based = FALSE, # If FALSE, equidistant knots are created
           spline_type = "P", # "B" or "P"-Spline
           init_method = "lmls", # Only for P-Spline: "lmls", "ols", "sample_statistics" (mean and sd), and "estimation_result" from previous estimations (e.g. B-Spline)
           estimation_result = NULL, # does only have to be specified if init_method == "estimation_result"
           # Controls that do not have to be changed and are working well on default:
           outer_tol = 1e-5,
           mu_tol = 1e-5,
           sigma_tol = 1e-5,
           maxit_outer = 20,
           maxit_inner_mu = 1000,
           maxit_inner_sigma = 1000,
           lambda_criterion = "GAIC",
           init_lambda_mu = 0.5,
           init_lambda_sigma = 100,
           trace = TRUE,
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
    if (length(x) < 100) {
      warning("It is recommended to use more than 100 observations.")
    }
    if (!(init_method %in% c("lmls", "ols", "sample_statistics", "estimation_result"))) {
      stop(
        "\"init_method\" must be one of \"lmls\", \"ols\",
           \"sample_statistics\" or \"estimation_result\".."
      )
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
      
      Z <- CreateBasis(z, a, b, m, l,
                       quantile_based = quantile_based)
    }
    
    # If traced, calculate time taken for algorithm
    if(trace) {
      start_time <- Sys.time()
    }
    
    # Calculation of B-Spline: ----
    if (spline_type == "B") {
      estimation <-
        tryCatch(
          EstimateBSpline(Z, y),
          error = function(e) { 
            if (trace) {
              cat("Numerical problems occured. Automatically reducing number of knots and restarting optimization...\n\n")
            }
            # When facing error or warning (especially no convergence) => reduce number of knots by 1
            while (m > 1) {
              m <- m - 1
              Z <- CreateBasis(z, a, b, m, l,
                                quantile_based = quantile_based)
              tryCatch({
                estimation <- EstimateBSpline(Z, y)
                break # if no error or warning, loop will break here and return estimation output
              },
              # also catch error and warning in while-loop re-estimation
              error = function(e) {}, 
              warning = function(w) {}
              )
              # end here if no break is reached => next 'while' iteration => m will be further reduced
            }
            return(estimation) # end here is break in the above while loop is reached => estimation will be returned
          },
          # same procedure for warnings:
          warning = function(w) {
            while (m > 2) {
              m <- m - 1
              Z <- CreateBasis(z, a, b, m, l,
                               quantile_based = quantile_based)
              tryCatch({
                estimation <- EstimateBSpline(Z, y)
                break # if no error or warning, loop will break here and return estimation output
              },
              # also catch error and warning in while loop re-estimation
              error = function(e) {}, 
              warning = function(w) {}
              )
              # end here if no break is reached => next 'while' iteration => m will be further reduced
              if(m == 2) {stop("Something went wrong. Automatic knot reduction reduced knots to 1 but there need to be at least 2.")}
            }
            return(estimation) # end here if break in the above while loop is reached => estimation will be returned
          }
        )
    
      # Calculation of P-Spline: ----
    } 
    else if (spline_type == "P") {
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
            init_lambda_mu = init_lambda_mu,
            init_lambda_sigma = init_lambda_sigma,
            trace = trace,
            order_penalty_matrix = order_penalty_matrix
          )
        },
        error = function(e) { 
          # When facing numerical computation error: reduce number of knots by 1, recalculate Z and re-estimate P-Spline
          # Only catch error, not warnings, since many warnings are implemented our functions (see input validation!)
          
          if (trace) {
            cat("Numerical problems occured. Automatically reducing number of knots and restarting optimization...\n\n")
          }
          
          while (m > 2) {
            m <- m - 1
            Z <- CreateBasis(z, a, b, m, l,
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
                  init_lambda_mu = init_lambda_mu,
                  init_lambda_sigma = init_lambda_sigma,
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
            if(m == 2) {stop("Something went wrong. Automatic knot reduction reduced knots to 1 but there need to be at least 2.")}
          }
          
          return(estimation) # if break is reached, i.e. estimation successful, return estimation result
        })
    } else {
      stop(
        "\"spline_type\" type must be one of \"P\" or \"B\" which stands for \"P-Spline\" or \"B-Spline\" respectively."
      )
    }
    
    # Final assurance if estimation was successful
    if (!inherits(estimation, "SplineEstimation")) {
      stop("Error in P-Spline estimation. Number of observations probably too low.")
    } else {
      # If yes and number of knots was reduced, send out warning that informs the user about this fact.
      # Store the inital number of knots as an information in output
      m <- estimation$basis_matrix$knots$m
      if (m_init != m) {
        warning_text <-
          paste0(
            "The inital number of knots m = ", m_init,
            " was too large and led to numerical problems ",
            "It was automatically reduced to m = ", m,
            " knots and the Z-matrix was recalculated. You can access it in the estimation output."
          )
        warning(warning_text)
        estimation$algorithm$init_knots <- m_init
      }
    }
    
    # If traced, print out time elapsed
    if (trace) {
      time_elapsed <- Sys.time() - start_time
      
      if (units(time_elapsed) == "secs") {
        cat("Time elapsed: [", sprintf("%.2f", time_elapsed), "s]\n", 
            sep = ""
        )
      } else if (units(time_elapsed) == "mins") {
        time_elapsed_secs <- 
          sprintf("%.f", (as.numeric((time_elapsed)) %% 1) * 100)
        cat(
          "Time elapsed: [", sprintf("%.f", time_elapsed), "m ", 
          time_elapsed_secs, "s]\n",
          sep = ""
        )
      }
    }
    
    return(estimation)
  }
