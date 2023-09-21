########################################
# Calculation of basis function matrix
########################################

#' Calculation of basis functions and Z-matrix
#' 
#' @description
#' Calculates the values of basis functions among the range of a given explanatory variable \code{z} and stores them column-wise into a basis matrix \eqn{\bold{Z}}. Based on the basis matrix, B- and P-Splines will be calculated.
#' 
#' In total, there are \eqn{d = m + l - 1} basis functions \eqn{B_j}, where \eqn{j = 1,...,d}. Each of the \eqn{l} functions is defined by a recursive formula (Fahrmeier et al., 2015), which is based on the degree \code{l}, positions of the knots \eqn{\kappa_j}, and the vector of the explanatory variable \code{z}.
#' 
#' For \eqn{l \geq 1}:
#' \deqn{B^{l}_{j}(z)= \frac{z-\kappa_{j-l}}{\kappa_{j}-\kappa_{j-l}} B^{l-1}_{j-1}(z) + \frac{\kappa_{j+1}-z}{\kappa_{j+1}-\kappa_{j+1-l}} B^{l-1}_{j}(z)}
#' For \eqn{l = 1}:
#' \deqn{I(\kappa_j \leq z < \kappa_{j+1}) = \begin{cases}
#'    1 & \text{if } \kappa_j \leq z < \kappa_{j+1},\text{ }j = 1, ..., d-1 \\
#'    0 & \text{otherwise}
#' \end{cases}}
#' The vector of knots is either quantile-based or equidistant and consists of \code{m} inner knots and \code{2l} which are equally distributed on both sides of the inner knots:
#' \eqn{\kappa_{1-l}, ...,\kappa_1, ..., \kappa_m, ... \kappa_{m+l}}.
#' 
#' @param z vector of the explanatory variable.
#' @param a lower bound of the basis function calculation interval; Default is min(z). Do not change if not necessary.
#' @param b upper bound of the basis function calculation interval; Default is max(z). Do not change if not necessary.
#' @param m number of inner knots \eqn{\kappa_j}.
#' @param l degree of the basis functions. Affects the flexibility of the spline. Degree \code{l = 3} is often used.
#' @param quantile_based logical. Specifies whether calculation is based on quantile-based (\code{TRUE}) or equidistant \code{FALSE} knots (default).
#' @param original_run logical. Is it the original run (\code{TRUE}) or a recursive run (\code{FALSE})? Internal use only. Do not change.
#' @param knots_vec vector of the knots. Internal use only. Do not specify.
#' @return A matrix object of dimensions \eqn{n \times d}. With \code{attributes(object)} you can access information about the creation of the basis matrix like \code{degree, knots, knots_vec, number_basis_functions, z, n}, and possible \code{transformation}s.
#' @references Eilers, P. H., & Marx, B. D. (2021). Practical Smoothing: The Joys of P-splines. Cambridge: Cambridge University Press.
#' @references Fahrmeir, L., Kneib, T., Lang, S., & Marx, B. (2013). Regression: Models, Methods and Applications. SpringerLink Bücher. Berlin, Heidelberg: Springer.
#' @examples 
#' library(asp23pSpline)
#' # Generate Data
#' set.seed(9)
#' data <- GenerateData(n = 1000, min = 0, max = 25)
#' # Calculate and print basis matrix Z
#' Z <- CreateBasis(z = data$x, m = 30, l = 3)
#' print(Z)[1:10, 1:10]
#' # Plot basis curves
#' PlotBasisCurves(Z)
#' 
#' @export CreateBasis
CreateBasis <-
  function(z,
           a = min(z),
           b = max(z),
           m = 30,
           l = 3,
           quantile_based = FALSE,
           original_run = TRUE,
           knots_vec = NULL) {
    # Creating vector of knots depending on interval [a, b], number of knots m ----
    # (only on first run)
    # Knots are by default equidistant;
    if (original_run) {
      knots_vec <- CreateKnots(a, b, m, quantile_based = quantile_based, z = z)
      # Input validation:
      if (l < 0) {
        stop("Degree of the basis function needs to be positve.")
      }
      if (m < 2) {
        stop("There must be m > 1 knots.")
      }
      if (a > b) {
        warning("The left border must be smaller than the right border: a < b. Automatically swapping boders.")
        x <- a
        a <- b
        b <- x
      }
      if (a > min(z)) {
        warning("The left border a is set to min(z).")
        a <- min(z)
      }
      if (b < max(z)) {
        warning("The right border b is set to max(z).")
        b <- max(z)
      }
    }
    
    # Calculate number of basis functions (d)
    d <- m + l - 1
    
    # Create empty basis matrix that will be filled in the the recursive calc.
    bmatrix <- matrix(0, ncol = d, nrow = length(z))
    
    # Create extended knots vector
    if (l > 0) {
      if(quantile_based) { # continue with the length of the distance between the smallest and largest knots
        h_left <- knots_vec[2] - knots_vec[1]
        h_right <- knots_vec[m] - knots_vec[m - 1]
        ext_left <- knots_vec[1] - seq(1, l) * h_left
        ext_left <- sort(ext_left)
        ext_right <- knots_vec[m] + seq(1, l) * h_right
        knots_vec_ext <- c(ext_left, knots_vec, ext_right)
      } else { # equidistant
        h <- (b - a) / (m - 1)
        ext_left <- knots_vec[1] - seq(1, l) * h
        ext_left <- sort(ext_left)
        ext_right <- knots_vec[m] + seq(1, l) * h
        knots_vec_ext <- c(ext_left, knots_vec, ext_right) 
      }
      
      # Calculation of recursive basis matrix (one degree smaller):
      recbasis <-
        CreateBasis(z, a, b, m, l - 1, 
                    quantile_based = quantile_based,
                    original_run = FALSE, knots_vec)
      
      for (j in 1:d) {
        # Calculate recursive basis matrices
          # Column (basis function) before current one
        recursive_before <-
          if (j - 1 >= 1) {
            recbasis[, j - 1]
          } else {
            rep(0, length(z))
          }
          # Current column (basis function)
        recursive_current <-
          if (j < d) {
            recbasis[, j]
          } else {
            rep(0, length(z))
          }
        
        # Filling columns 1 to d with the help of basis function formula ----
        bmatrix[, j] <-
          (z - knots_vec_ext[j]) / (knots_vec_ext[j + l] - knots_vec_ext[j]) * recursive_before +
          (knots_vec_ext[j + l + 1] - z) / (knots_vec_ext[j + l + 1] - knots_vec_ext[j + 1]) * recursive_current
      }
      
      # When arriving at degree == 0 in recursive calculation, ---- 
      # calculate basis function with the help of indicator function and not the formula above ----
    } 
    else if (l == 0) {
        b0 <- function(d, z, knots_vec) {
          d <- m + l - 1
          bmatrix <- matrix(0, ncol = d, nrow = length(z))
          for (j in 1:d) {
            bmatrix[, j] <-
              indBasis(z, m, knots_vec, j)
          }
          return(bmatrix)
        }
      bmatrix <- b0(d, z, knots_vec)
      if(!original_run) {
        return(bmatrix)
      }
    }

    # Return final basis matrix ----
    # This point is only reached in the original run
    if (original_run) {
      # Rename basis function columns and output to book notation Z
      colnames(bmatrix) <- paste0("B", seq(1, d))
      Z <- bmatrix
      
      # Assign attributes to Z output
      attr(Z, "interval") <- c(a, b)
      attr(Z, "degree") <- l
      attr(Z, "knots") <- m
      attr(Z, "knots_vec") <- knots_vec
      attr(Z, "knots_arrangement") <- ifelse(quantile_based, "quantile-based", "equidistant")
      attr(Z, "number_basis_functions") <- d
      attr(Z, "z") <- z
      attr(Z, "n") <- length(z)
      attr(Z, "transformations") <- "none"
      
      return(Z)
    }
    
    # Return basis matrix in the recursive runs ----
    return(bmatrix) 
  }


########################################
# Calculation of weighted basis matrix
########################################

#' CreateWeightedBasis
#'
#' Calculation of weighted basis functions
#' @noRd
#' @keywords internal
CreateWeightedBasis <-
  function(Z, weights, parameter, penalized = FALSE) {
    
    # Calculate weighted basis matrix
    weighted_Z <- Z %*% diag(c(weights))
    # Rename columns and assign attributes from original basis matrix
    colnames(weighted_Z) <- paste0("W", colnames(Z))
    attributes(weighted_Z) <- attributes(Z)
    # Assign information which transformation was performed
    if (penalized) {
      attr(weighted_Z, "transformations") <- "weighted and penalized"
    } else {
      attr(weighted_Z, "transformations") <- "weighted"
    }
    # Assign information if it is the weighted basis matrix for location or scale
    attr(weighted_Z, "parameter") <- parameter
    
    return(weighted_Z)
  }
