#######################################
# B- and P-Spline estimation function
# Final function for the user
#######################################

#' Estimating B- and P-Spline models for location and scale
#'
#' @description
#' Estimates a Gaussian Additive Model for Location- and Scale for a normally distributed response variable
#' and a single covariate using B- and P-Splines. The model assumed in the fitting process is as follows:
#' \deqn{y_i \overset{iid}{\sim} N(\bold{x_i'\beta},\text{ }\exp(\bold{z_i'\gamma})^2)}
#' @details 
#' The scope of the function includes the calculation of basis functions and the corresponding basis matrix \eqn{\bold{Z}} based on the input arguments.
#' For the B-Splines estimation we combine elements from Hannes Riebl's Weighted Least Squares \emph{WLS} implementation in his \emph{lmls}-package and the Iterativey Reweighted Least Squares method, presented by Stasinopoulous et al. (2017).
#' Our method uses a Quasi-Newton scoring algorithm using Weighted Least Squares (\emph{WLS}) and elements of Iteratively Reweighted Least Squares \emph{IRLS} like backfitting. 
#' However, the estimation of P-Splines completely follows and RS-algorithm of Stasinopoulos et al. (2017).
#' After initialization (e.g., PWLS, OLS, sample statistics, ...), within outer iterations 
#' two inner optimization algorithms for the location \eqn{\mu} and the scale parameter \eqn{\sigma} take place, respectively.
#' The inner iterations are performed just like in the RS-algorithm of Stasinopoulos et al. (2017).  First, while the location parameter is optimized, the distribution parameter is held constant. This optimziation is performed iteratively via Iteratively Reweighted Least Squares, Quasi-Newton-Scoring and backfitting.
#' After convergence the second step of an inner optimization is to find the optimal smoothness penalty parameter \eqn{\lambda} based on the minimization of a chosen target function. These are based on an in-sample goodness of fit criterion like \emph{GAIC} or \emph{GCV/MSE}.
#' We optimize the smoothness parameter \eqn{\lambda} using the \emph{BFGS} algorithm from the R \code{optim()} function. Lastly, the respective parameter is updated using PWLS. Afterwards, the same optimization procedure is repeated for the scale parameter.
#' The outer iterations and consequently the algorithm stops when the global deviance between two outer iterations converges. When this is the case, the penalized maximum-likelihood estimates are found for 
#' \eqn{\bold{\beta}}, \eqn{\bold{\gamma}}, \eqn{\mu}, and \eqn{\sigma}. 
#' Note that \eqn{\sigma_i} is log-linked to the linear predictor \eqn{\bold{z_i'\gamma}}.
#' 
#' Possible numerical errors that come from an inadequate initial number of knots 
#' \code{m} (e.g., too few observations) are handled by an automatic reduction of knots until the calculations are numerically solvable.
#' 
#' The \code{EstimateSplines()} function is considered as the main function of this package.
#'
#' @param x vector of the explanatory variable. 
#' @param y vector of the response variable.
#' @param knots initial number of knots \code{m} for the basis functions (default = \code{30}).
#' Most of the time, when inconveniences in the output occur, the initial number of knots was set too high compared to the number of observations. To fix it, reduce and try again.
#' When numerical errors occur our algorithm implements an automatic knot reduction and prints a warning.
#' @param penalized logical. Set \code{TRUE} to fit a P-Spline and \code{FALSE} to fit a B-Spline model.
#' @param degree degree of the basis functions \code{l} (default = \code{3}).
#' @param quantile_based logical. If \code{TRUE} quantile-based knots are computed, otherwise the computation uses equidistant knots (default). Note that for quantile-based knots the estimation of P-Splines might not be totally correct since our implementation uses the same penalty matrix \eqn{\bold{K}} as with equidistant knots.
#' @param init_method one of \code{"PWLS"} (=\emph{Penalized Weighted Least squares}), \code{"WLS"} (=\emph{Weighted Least squares}), \code{"B"} (=\emph{B-Spline}) or \code{"samplestats"} (=\emph{mean and standard deviation}). 
#' Specifies the initialization method for the optimization algorithms for B- and P-Splines, respectively. 
#' The algorithm should converge to approximately the same values of \eqn{\hat{\mu}}, \eqn{\hat{\sigma}}, and the global deviance. However, the convergence speed might differ significantly depending on the initialization method.
#' When input equals \code{"B"} the P-Spline estimation will be initialized with a previously fitted B-Spline model.
#' If \code{"PWLS"} is selected but the desired output is a B-Spline, it automatically changes the method to \code{"WLS"}. Generally, \code{"PWLS"} should be chosen with care since a good guess for initial penalization parameters is necessary for \code{init_lambda_mu} and \code{init_lambda_sigma}.
#' @param knot_reduction logical. If \code{TRUE} our program automatically reduces the number of knots when a numerical error with current settings appears (e.g., singularity) or when global deviance or estimated parameter values shoot up in optimization.
#' This often happens when too few observations come together with too many knots set by the user.
#' @param outer_tol relative convergence tolerance for the global deviance in the outer iterations.
#' @param mu_tol relative convergence tolerance for the global deviance in the inner iterations on optimizing \eqn{\bold{\mu}} \emph{(P-Spline only)}.
#' @param sigma_tol relative convergence tolerance for the global deviance in the inner iterations on optimizing \eqn{\bold{\sigma}} \emph{(P-Spline only)}.
#' @param maxit_outer maximum number of iterations for the global outer loops.
#' @param maxit_inner_mu maximum number of iterations for each of the inner \eqn{\bold{\mu}} optimization loops \emph{(P-Spline only)}.
#' @param maxit_inner_sigma maximum number of iterations for each of the inner \eqn{\bold{\sigma}} optimization loops \emph{(P-Spline only)}.
#' @param lambda_criterion one of \code{GAIC} (= Generalized Akaike Information Criterion) or \code{GCV} (= Generalized Cross Validation). 
#' Selects the target function that will be minimized in order to find an optimal value of the penalty parameters \eqn{\lambda} in the predictors for location and scale \emph{(P-Spline only)}.
#' @param init_lambda_mu initial value used for initialization if \code{"PWLS"} is selected as initialization method. Further used to find optimal penalization parameter for \eqn{\bold{\mu}} in first outer iteration. 
#' In subsequent iterations the last optimal value will be used. Recommended to set relatively low (close to zero). You can also play around with this value when you are afraid that only a local minimum was found \emph{(P-Spline only)}.
#' @param init_lambda_sigma initial value used for initialization if \code{"PWLS"} is selected as initialization method. Further used to find optimal penalization parameter for \eqn{\bold{\sigma}} in first outer iteration. 
#' In subsequent iterations the last optimal value will be used.
#' Especially for scale it could speed up run time when starting with a higher value. You can also play around with this value when you are afraid that only a local minimum was found \emph{(P-Spline only)}.
#' @param order_penalty_matrix number that defines the order of the 
#' differences matrices \eqn{\bold{D}} used for the calculation of the penalty matrix \eqn{\bold{K}} in the additional smoothing term \emph{(P-Spline only)}. Default is \code{2}, as recommended in the literature (Fahrmeir et al., 2013). Do not change, if not necessary.
#' @param trace logical. Should detailed information on the state of the optimization algorithm be printed to the console?
#' @return A fitted model estimation output for location and scale stored as a list object of class \code{SplineEstimation}.
#' The object stores the following information:
#'  \itemize{
#'    \item \code{data}: contains the vectors of the explanatory variable and the response. 
#'    If generated by \code{GenerateData()} the DGP parameters are stored in the attributes of this object.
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
#'    i.e., the \code{type}, \code{init_method}, \code{estimation_method}, \code{iterations}, \code{convergence}, \code{controls} and \code{lambda_criterion} for P-Splines. 
#'    \item \code{goodness_of_fit}: list of information criteria \code{global_deviance}, \code{logLik}, \code{AIC},
#'    and \code{BIC} for the goodness of fit of the model.
#'    \item \code{df}, \code{effective_df}: 
#'    list of the degrees of freedom for the fit and the residuals. 
#'    For P-Splines the effective degrees of freedom for the residuals are calculated as the sum of the traces of the smoother matrices for location and scale \eqn{\bold{S}}.
#'    \item \code{vcov}: list of the variance-covariance matrices for the estimated weight parameters in the linear predictors.
#'    \item \code{type}: character that tells if a B-Spline or P-Spline was estimated.
#'    }
#'  Most of the outputs in this list are stored for both location and scale.
#' @note 
#' The \code{SplineEstimation} object works with the following generic R functions: 
#' \code{summary()}, \code{fitted()}, \code{predict()}, \code{coef()}, \code{residuals()}, \code{AIC()}, \code{BIC()}, \code{logLik()}, and \code{deviance()}
#' @references Broyden, C. G. (1970). The convergence of a class of double-rank minimization algorithms 1. general considerations. IMA Journal of Applied Mathematics, 6 (1), 76–90.
#' @references Eilers, P. H., & Marx, B. D. (2021). Practical Smoothing: The Joys of P-splines. Cambridge: Cambridge University Press.
#' @references Fahrmeir, L., Kneib, T., Lang, S., & Marx, B. (2013). Regression: Models, Methods and Applications. SpringerLink Bücher. Berlin, Heidelberg: Springer.
#' @references Riebl, H., (2022) Location-Scale Regression and the \emph{lmls} Package, CRAN
#' @references Stasinopoulos, M. D., Rigby, R. A., Heller, G. Z., Voudouris, V., & de Bastiani, F. (2017). Flexible Regression and Smoothing: Using GAMLSS in R. New York: Chapman and Hall/CRC, 1 ed.
#' @examples 
#' library(asp23pSpline)
#' # Generating data
#' set.seed(9)
#' data <- GenerateData(n = 500, min = 0, max = 25)
#' # Estimation of B-Spline
#' modelB <- 
#'  EstimateSplines(
#'    x = data$x, 
#'    y = data$y, 
#'    penalized = FALSE,
#'    knots = 30, degree = 3,
#'    trace = FALSE
#'    )
#' summary(modelB)
#' plotB <- 
#'  PlotSplines(
#'    modelB,
#'    CI = TRUE, level = 0.95, 
#'    legend = TRUE
#'    )
#' plotB
#' # Estimation of P-Spline
#' modelP <-
#'  EstimateSplines(
#'    x = data$x, 
#'    y = data$y, 
#'    penalized = TRUE,
#'    knots = 30, degree = 3,
#'    lambda_criterion = "GAIC",
#'    trace = FALSE
#'  ) 
#' summary(modelP)
#' plotP <- 
#'  PlotSplines(
#'    modelP, 
#'    CI = TRUE, 
#'    level = 0.95, 
#'    legend = TRUE
#'    )
#' plotP
#' # Get AIC of estimation
#' AIC(modelP)
#' # Get predictions for new data
#' predict(modelP, newdata = c(1, 5, 10, 20), which = "location")
#' # Plot fitted location vs. residuals
#' plot(
#'  fitted(modelP, "location"), residuals(modelP), 
#'  main = "Fit vs. Residuals",
#'  xlab = "fitted value", ylab = "residual"
#'  )
#' @import lmls
#' @export EstimateSplines
EstimateSplines <-
  function(x,
           y,
           penalized = TRUE, # "B" or "P"-Spline
           knots = 30, # number of knots
           degree = 3, # degree of basis function
           quantile_based = FALSE, # If FALSE, equidistant knots are created
           init_method = "WLS", # Weighted Least Squares
           # Controls that do not have to be changed and are working well on default:
           knot_reduction = TRUE,
           outer_tol = 1e-5,
           mu_tol = 1e-5,
           sigma_tol = 1e-5,
           maxit_outer = 100,
           maxit_inner_mu = 50,
           maxit_inner_sigma = 50,
           lambda_criterion = "GAIC",
           init_lambda_mu = 0.1,
           init_lambda_sigma = 200,
           order_penalty_matrix = 2,
           trace = TRUE) {

    # Input validation
    if(init_lambda_mu < 0 | init_lambda_sigma < 0 | 
       order_penalty_matrix < 1 | maxit_outer <= 0 | maxit_inner_mu <= 0 | maxit_inner_sigma <= 0 |
       sigma_tol <= 0 | mu_tol <= 0 | outer_tol <= 0) {
      stop("Invalid control arguments. Check your inputs.")
    }
    
    n <- length(x)
    if (n != length(y)) {
      stop("Lengths of x and y differ.")
    }
    if (n < 100) {
      warning("It is recommended to use more than 100 observations.")
    }
    if (!(init_method %in% c("PWLS", "WLS", "B", "OLS", "samplestats"))) {
      stop(
        "\"init_method\" must be one of \"PWLS\", \"WLS\", \"B\", \"OLS\", or
           \"samplestats\"."
      )
    }
    if(!penalized & init_method == "B") {
      stop("B-Spline can not be initialized B-Spline. Please change \"init_method\".")
    }
    
    if(knots < 2) {
      stop("Less than two knots are not allowed.")
    }
    
    # To be consistent with all other scripts and the teaching books, rename variables to shorter book notation
    m <- knots
    l <- degree
    a <- min(x)
    b <- max(x)

    
    # If traced, calculate time taken for algorithm
    if(trace) {
      start_time <- Sys.time()
    }
    
    estimation <- NA
    
    # Estimation of B-Spline: ----
    if (!penalized) {
      # No PWLS estimation possible for unpenalized Splines
      if(init_method == "PWLS") {
        init_method <- "WLS"
        warning("Initialization method is adjusted to \"WLS\" in B-Spline model.")
      }
      estimation <-
        tryCatch(
          EstimateBSpline(
            x, y,
            knots = m, degree,
            quantile_based,
            init_method, 
            outer_tol,
            maxit_outer,
            trace,
            knot_reduction,
            n = n
            ),
          error = function(e) { 
            if(!knot_reduction) {
              warning("Error occured. It is recommended to use less knots or to activate automatic knot reduction.")
              stop(e)}
            if (trace) cat("\f")
            # When facing error and knot reduction is activated (especially no convergence) 
              # => reduce number of knots by 1
            while (m > 2) {
              m <- m - 1
              tryCatch({
                estimation <- 
                  EstimateBSpline(
                    x, y,
                    knots = m, degree,
                    quantile_based,
                    init_method, 
                    outer_tol,
                    maxit_outer,
                    trace,
                    knot_reduction,
                    n = n
                    )
                break # if no error or warning, loop will break here and return estimation output
              },
              # also catch error in while-loop re-estimation with less knots
              error = function(e) {
                if (trace) {cat("\f")}
              }
              )
              # end here if no break is reached => next 'while' iteration => m will be further reduced
            }
            if(!inherits(estimation, "SplineEstimation")) {
              stop("Something went wrong. Automatic knot reduction reduced knots to 1 but there need to be at least 2.")
            }
            return(estimation) # end here if break in the above while loop is reached => estimation will be returned
          }
        )
    
      # Estimation of P-Spline: ----
    } else if (penalized) {
      estimation <-
        tryCatch({
          EstimatePSpline(
            x,
            y,
            knots = m, degree,
            quantile_based,
            init_method = init_method,
            outer_tol = outer_tol,
            mu_tol = mu_tol,
            sigma_tol = sigma_tol,
            maxit_outer = maxit_outer,
            maxit_inner_mu = maxit_inner_mu,
            maxit_inner_sigma = maxit_inner_sigma,
            lambda_criterion = lambda_criterion,
            init_lambda_mu = init_lambda_mu,
            init_lambda_sigma = init_lambda_sigma,
            order_penalty_matrix = order_penalty_matrix,
            trace = trace,
            knot_reduction,
            n = n
          )
        },
        error = function(e) {
          if(!knot_reduction) {
            warning("Error occured. It is recommended to use less knots or to activate automatic knot reduction.")
            stop(e)
          }
          if (trace) cat("\f")
          # When facing numerical computation error and knot reduction is activated:
            # => reduce number of knots by 1, recalculate Z and re-estimate P-Spline
          # Only catch error, not warnings, since many warnings are implemented our functions (see input validation!)
          while (m > 2) {
            m <- m - 1
            tryCatch({
              estimation <-
                EstimatePSpline(
                  x,
                  y,
                  knots = m, degree,
                  quantile_based,
                  init_method = init_method,
                  outer_tol = outer_tol,
                  mu_tol = mu_tol,
                  sigma_tol = sigma_tol,
                  maxit_outer = maxit_outer,
                  maxit_inner_mu = maxit_inner_mu,
                  maxit_inner_sigma = maxit_inner_sigma,
                  lambda_criterion = lambda_criterion,
                  init_lambda_mu = init_lambda_mu,
                  init_lambda_sigma = init_lambda_sigma,
                  order_penalty_matrix = order_penalty_matrix,
                  trace = trace,
                  knot_reduction,
                  n = n
                )
              break # if no error or warning, loop will break here and return estimation output
            },
            # also catch error in while loop re-estimation with less knots
            error = function(e) {
              if (trace) cat("\f")
            }
            )
            # end here if no break is reached => next 'while' iteration => m will be further reduced
          }
          if(!inherits(estimation, "SplineEstimation")) {
            stop("Something went wrong. Automatic knot reduction reduced knots to 1 but there need to be at least 2.")
          }
          return(estimation) # if break is reached, i.e. estimation successful, return estimation result
          }
        )
    } else {
      stop(
        "\"penalized\" must be either TRUE (for P-Spline) or FALSE (for B-Spline)."
      )
    }
    
    # Final assurance if estimation was successful
    if (!inherits(estimation, "SplineEstimation")) {
      stop("Error in P-Spline estimation. Number of observations probably too low.")
    } else {
      # If yes and number of m was reduced, send out warning that informs the user about this fact.
      m <- estimation$basis_matrix$knots$m
      if (knots != m) {
        warning_text <-
          paste0(
            "The inital number of knots m = ", knots,
            " was too large and led to numerical problems ",
            "It was automatically reduced to m = ", m,
            " knots and the Z-matrix was recalculated. You can access it in the estimation output."
          )
        warning(warning_text)
        estimation$algorithm$init_knots <- knots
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
          sprintf("%.f", (as.numeric((time_elapsed)) %% 1) * 60)
        cat(
          "Time elapsed: [", sprintf("%.f", time_elapsed), "m ", 
          time_elapsed_secs, "s]\n",
          sep = ""
        )
      }
    }
    return(estimation)
  }
