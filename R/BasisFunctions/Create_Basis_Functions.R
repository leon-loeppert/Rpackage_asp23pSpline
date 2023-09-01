########################################
# Calculation of basis function matrix
########################################

#' CreateBasis
#'
#' Calculation of basis functions
#'
#' @param z Based on the data these are the x-values
#' @param a Start of the interval; start of the x-values
#' @param b End of the interval; end of the x-values
#' @param m Number of knots
#' @param l Degree of the basis functions (most common degree 3 is used when calculating a B-Spline, a high degree is choosen when a P-Spline is calculated)
#' @param first_run Argument, if its the first run - important for the knots calculation (default = TRUE)
#' @param original_run Argument, if its the original run (default = TRUE)
#' @param knots_vec Vector of the knots (default = NULL). For internal recursive calculation only.
#' @return An object with attributes (Z-Matrix, degree, knots, knots_vec, number of basis functions, z-values, n, transformation) 
#' @examples
#' CreateBasis (z, 1, 20, 20, 3)
CreateBasis <-
  function(z,
           a = min(z),
           b = max(z),
           m,
           l,
           quantile_based = FALSE,
           first_run = TRUE,
           original_run = TRUE,
           knots_vec = NULL) {
    # Creating vector of knots depending on interval [a, b], number of knots m ----
    # (only on first run)
    # Knots are by default equidistant;
    if (first_run) {
      knots_vec <- CreateKnots(a, b, m, quantile_based = quantile_based, z = z)
      
      # Input validation:
      if (l < 0) {
        stop("l of the basis function needs to be positve.")
      }
      
      if (m < 2) {
        stop("There must be m > 1 knots.")
      }
      if (a > b) {
        stop("The left border must be smaller than the right border: a < b")
      }
      if (a > min(z)) {
        warning("The left border a is set to min(z).")
        a <- min(z)
      }
      if (b < max(z)) {
        warning("The right border b is set to max(z).")
        b <- max(z)
      }
      
      first_run <- FALSE
    }
    
    # Calculate number of basis functions (d)
    d <- m + l - 1
    
    # Create empty basis matrix that will be filled in the the recursive calc.
    bmatrix <- matrix(0, ncol = d, nrow = length(z))
    
    # Create extended knots vector
    if (l > 0) {
      h <- (b - a) / (m - 1)
      ext_left <- knots_vec[1] - seq(1, l) * h
      ext_left <- ext_left[order(ext_left)]
      ext_right <- knots_vec[length(knots_vec)] + seq(1, l) * h
      knots_vec_ext <- c(ext_left, knots_vec, ext_right)
      
      # Calculation of recursive basis matrix (one degree smaller):
      recbasis <-
        CreateBasis(z, a, b, m, l - 1, 
                    quantile_based = quantile_based,
                    first_run, original_run = FALSE, knots_vec)
      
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
    } else if (l == 0) {
      b0 <- function(d, z, knots_vec) {
        d <- m + l - 1
        bmatrix <- matrix(0, ncol = d, nrow = length(z))
        for (j in 1:d) {
          bmatrix[, j] <-
            ind(z, m, knots_vec, j)
        }
        return(bmatrix)
      }
      bmatrix0 <- b0(d, z, knots_vec)
      return(bmatrix0)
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
#' Implementation of weighted basis functions
#'
#' @param z Based on the data these are the x-values
#' @param weights The previous calculated weights (for penalized or weighted basis functions)
#' @param parameter Assigns information if it is basis matrix for location or scale. For internal use only.
#' @param purpose The purpose of the calculated Basis ("weighted", "penalized"). Input will be stored in its attributes and is for internal use only.
#' @return An object with attributes (weighted Z-Matrix, degree, knots, knots_vec, number of basis functions, z-values, n, transformation)
#' @examples
#' CreateWeightedBasis (Z, weights, penalized = TRUE)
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
