################################
# Plot Functions
# for Basis matrix and Splines
################################

#' Plot the basis curves of basis matrix object
#'
#' @description
#' Plots all basis functions of a basis matrix \eqn{\bold{Z}}. This can either be an 
#' untransformed, weighted, or weighted and penalized basis matrix.
#' 
#' @param Z basis matrix object. This is either manually calculated by \code{CreateBasis()}
#' or can be extracted from the model output of \code{EstimateSplines()}: e.g., \code{model$basis_matrix$Z} or \code{model$weighted_basis$location}.
#' @param legend logical. Should a legend be shown?
#' @return A \code{ggplot2} object showing the \eqn{d} basis functions of a basis matrix \code{Z} in different colors. 
#' The title and caption contain information about possible transformations that have been applied as well as the knots and degree of the basis function.
#' @examples
#' library(asp23pSpline)
#' # Generate Data
#' set.seed(9)
#' data <- GenerateData(n = 500, min = 0, max = 25)
#' # Calculate basis matrix
#' Z <- 
#'   CreateBasis(
#'     z = data$x,
#'     m = 30, 
#'     l = 3
#'     )
#' # Plot untransformed basis curves
#' PlotBasisCurves(Z)
#' # Estimate B-Spline
#' modelB <- 
#'   EstimateSplines(
#'     x = data$x, y = data$y,
#'     spline_type = "B",
#'     knots = 30, 
#'     degree = 3
#'     )
#' # Plot weighted basis functions for location
#' Z_weighted_loc <- modelB$weighted_basis$location
#' PlotBasisCurves(Z_weighted_loc)
#' @import ggplot2 
#' @export PlotBasisCurves
PlotBasisCurves <- function(Z, legend = FALSE) {
 
  # Extract needed parameters from attributes
  attrZ <- attributes(Z)
  d <- attrZ$number_basis_functions
  z <- attrZ$z
  n <- attrZ$n
  knots_vec <- attributes(Z)$knots_vec
  basis_type <- attributes(Z)$transformations
  
  # Create a data frame for plotting
  plot_data <-
    data.frame(
      x = rep(z, times = d),
      y = c(Z),
      element = rep(1:d, each = n)
    )
  
  # Setting up the plot ----
  plt <-
    ggplot(plot_data, aes(
      x = x,
      y = y,
      color = factor(element)
    ))
  
  plt <- 
    plt +
    geom_line(show.legend = legend) +
    geom_vline(
      xintercept = knots_vec,
      lty = 2,
      col = "grey",
      linewidth = 0.4
    ) +
    xlab("z") +
    ylab("B(z)") +
    labs(color = "Basis Function") +
    ggtitle(ifelse(
      basis_type == "none",
      paste("Basis functions of degree",l),
      ifelse(
        basis_type == "weighted",
        paste("Weighted basis functions"),
        paste("Penalized and weighted basis functions")
      )
    )) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))

  # Adding caption with basis matrix information
  l <- attrZ$degree
  m <- attrZ$knots
  knots_arrangement <- attrZ$knots_arrangement
  
  # Creating the caption text
  caption_text <- 
    substitute(
      "Note: The" ~ d ~ "underlying basis functions are of degree" ~ l ~ "and based on" ~ m ~ knots_arrangement ~ "knots.")
  opt_lambda <- attrZ$penalization_parameter
  opt_lambda_formatted <- sprintf("%.2f", opt_lambda)
  if(basis_type == "weighted and penalized") {
    caption_text <-
      substitute(
        caption_text~ "Optimal penalization parameter:" 
        ~lambda~ "=" ~opt_lambda_formatted)
  }
  
  plt <-
    plt + 
    labs(caption = caption_text) +
    theme(plot.caption = element_text(hjust = 0,
                                      size = 8)
    )
  
  return(plt)
}


#' Plot Splines, DGP, and data
#'
#' @description
#' Plot location and scale of B- and P-Splines as well as the generated data, and optionally the data generating process (\emph{DGP}).
#' Implements the calculation of confidence intervals around the mean.
#' Useful for comparison of the fitted values for location and scale between B- and P-Splines.
#' Can also be used for a graphical assessment of the P-Spline optimization algorithm by comparing the estimated Spline with its underlying data generating process. Titles and legend adjust automatically depending on the chosen input arguments.
#' @param model1 fitted Spline model object of class \code{SplineEstimation}. Can either be B- or P-Spline but type must differ from \code{model2}.
#' @param model2 fitted Spline model object of class \code{SplineEstimation}. Can either be B- or P-Spline but type must differ from \code{model1}.
#' @param CI logical. Should confidence intervals (\emph{CI}) be shown in the plot? For the DGP this corresponds to its tolerance interval (\emph{TI}). 
#' @param level number in the interval [0, 1] which describes the confidence level \eqn{1-\alpha} used for calculating quantiles from the t-distribution that are needed to construct confidence intervals.
#' @param legend logical. Should the legend be displayed?
#' @param show_B logical. Should the B-Spline be shown?
#' @param show_P logical. Should the P-Spline be shown?
#' @param show_DGP logical. Should the underlying DGP be shown? Only works when object of class \code{SplineEstimation} or data from the \code{GenerateData()} function is provided since the DGP is known here.
#' @param show_data logical. Should the data points be visualized?
#' @param data data frame object generated by the \code{GenerateData()} function. Mandatory if no \code{SplineEstimation} input is provided, e.g., you are interested in plotting the data and/or the DGP only.
#' @return Returns a \code{ggplot2} object showing location and scale for B- and P-Splines, the random data, and the underlying data generating function without noise. The exact output depends on the input arguments.
#' @examples
#' library(asp23pSpline)
#' # Generate Data
#' set.seed(9)
#' data <- GenerateData(n = 500, min = 0, max = 25)
#' # Plot data only
#' PlotSplines(data = data)
#' # Estimate B-Spline
#' modelB <- 
#'  EstimateSplines(
#'   x = data$x,
#'   y = data$y,
#'   spline_type = "B",
#'   trace = FALSE
#'   )
#' # Plot location and scale from B-Spline estimation
#' PlotSplines(
#'   model1 = modelB,
#'   CI = TRUE
#'   )
#' # Estimate P-Spline
#' modelP <-
#'   EstimateSplines(
#'     x = data$x,
#'     y = data$y,
#'     spline_type = "P",
#'     trace = FALSE
#'   )
#' # Plot location and scale from P-Spline estimation
#' PlotSplines(
#'   model1 = modelP,
#'   CI = TRUE
#'  )
#' # Compare B- and P-Spline in one plot
#' PlotSplines(
#'   model1 = modelB,
#'   model2 = modelP,
#'   CI = TRUE
#' )
#' # Show data generating process + tolerance interval (= TI)
#' PlotSplines(
#'   data = data,
#'   CI = TRUE,
#'   show_DGP = TRUE,
#'   show_data = FALSE,
#'   show_B = FALSE,
#'   show_P = FALSE
#' )
#' # Compare location and scale of estimated B-Spline with DGP + TI
#' PlotSplines(
#'   model1 = modelB,
#'   CI = TRUE,
#'   show_DGP = TRUE
#' )
#' # Compare location and scale of estimated P-Spline with DGP + TI
#' PlotSplines(
#'   model1 = modelP,
#'   CI = TRUE,
#'   show_DGP = TRUE
#' )
#' 
#' @import stats
#' @export PlotSplines
PlotSplines <- function(model1 = NULL,
                        model2 = NULL,
                        CI = TRUE,
                        level = 0.95,
                        legend = TRUE,
                        show_B = TRUE,
                        show_P = TRUE,
                        show_DGP = FALSE,
                        show_data = TRUE,
                        data = NULL) {
  # Input validation
  if(!is.null(model1) & !is.null(model2)) {
    if((model1$type == model2$type)) {
      stop("Model inputs must differ in Spline type.")
    }
  }
  
  # Setting up models
  modelB <- NULL
  modelP <- NULL

  # Check if input model is B- or P-Spline, respectively.  
  if(!is.null(model1)) {
    if(model1$type == "B-Spline") {
      modelB <- model1
    } else {
      modelP <- model1
    }
  }
  if(!is.null(model2)) {
    if(model2$type == "B-Spline") {
      modelB <- model2
    } else {
      modelP <- model2
    }
  }
  
  # Input validation
  if (
    # Wrong class for Spline Estimation inputs provided
    (!is.null(modelB) & !inherits(modelB, "SplineEstimation")) |
    (!is.null(modelP) & !inherits(modelP, "SplineEstimation")) |
    # If estimation inputs are wrong and also no data for DGP is provided => nothing to plot
    (!inherits(modelB, "SplineEstimation") & !inherits(modelP, "SplineEstimation") & is.null(data)) |
    # If none of the three inputs is provided
    (is.null(modelB) & is.null(modelP) & is.null(data))
  ) {
    stop(
      "Input object(s) must be of class \"SplineEstimation\" and/or generated data frame from GenerateData()."
    )
  }
  
  # If input not provided, corresponding graph is not shown
  if (is.null(modelB)) {
    show_B <- FALSE
  }
  
  if (is.null(modelP)) {
    show_P <- FALSE
  }
  
  # Initializing plot data
  if (!is.null(data) & show_B == FALSE & show_P == FALSE) {
    z <- data$x
    f <- data$y
    plot_input_data <- data.frame(x = z, f = f)
  }
  if (show_B) {
    B_mu_hat <- modelB$fitted$location
    data <- modelB$data
    z <- data$x
    f <- data$y
    plot_input_data <- data.frame(x = z, f = f)
    plot_input_data$B_mu_hat <- B_mu_hat
    
    basis_info <- modelB$basis_matrix
  }
  if (show_P) {
    P_mu_hat <- modelP$fitted$location
    data <- modelP$data
    attr(data, "DGP_parameters") <- attributes(modelP$data)$DGP_parameters
    z <- data$x
    f <- data$y
    plot_input_data <- data.frame(x = z, f = f)
    plot_input_data$P_mu_hat <- P_mu_hat
    
    lambda_mu <- modelP$penalization_parameters$location
    lambda_sigma <- modelP$penalization_parameters$scale
    
    basis_info <- modelP$basis_matrix
  }
  if(show_data == FALSE & show_B == FALSE & show_P == FALSE & show_DGP == FALSE) {
    stop("Nothing to display. Plotting stopped.")
  }
  
  n <- length(z)
  
  
  # Conditional title and color
  spline_type <- c("B-Spline", "P-Spline", "DGP")
  color <- c("dodgerblue2", "red", "black")
  
  # Plot with CI - Calculate CI
  if (CI == TRUE) {
    prob <- (1 + level) / 2
    
    if (show_B == TRUE) {
      # Calculating CI borders for B-Spline
      B_df <- modelB$df$residual
      B_t <- qt(prob, B_df)
      B_sigma_hat <- modelB$fitted$scale
      plot_input_data$B_CI_lower <- B_mu_hat - B_t * B_sigma_hat
      plot_input_data$B_CI_upper <- B_mu_hat + B_t * B_sigma_hat
    }
    
    if (show_P == TRUE) {
      # Calculating CI borders for P-Spline
      P_df <- modelP$effective_df$residual
      P_t <- qt(prob, P_df)
      P_sigma_hat <- modelP$fitted$scale
      plot_input_data$P_CI_lower <- P_mu_hat - P_t * P_sigma_hat
      plot_input_data$P_CI_upper <- P_mu_hat + P_t * P_sigma_hat
    }
    CI_alpha <- 0.1
  }
  
  CI_label <- 
    c(rep(paste0(level * 100, "% CI"), 2), paste0(level * 100, "% TI"))
  
  
  # Include real DGP function values
  if (show_DGP) {
    if (is.null(data) & is.null(model1) & is.null(model2)) {
      stop(
        "When plotting DGP you must specifiy a model of class \"SplineEstimation\" or \"data\" with an object from GenerateData() function."
      )
    }
    if (!("DGP_parameters" %in% names(attributes(data)))) {
      warning(
        "Input data must be from GenerateData() function. DGP is unknown and thus can not be shown."
      )
      show_DGP <- FALSE
    } else {
      DGP_params <- attributes(data)$DGP_parameters
      DGP_fn_mu <- function(x, params) {params[1] * x * sin(params[2] * x) + params[3] * x + params[4]}
      # Calculate real function TI
      if(CI == TRUE) {
        DGP_fn_sigma <- function(x, params) {exp(params[5] * cos(params[6] * (x - params[7])) + params[8])}
        
        DGP_x <- seq(min(z), max(z), by = 0.01)
        DGP_mu <- DGP_fn_mu(DGP_x, DGP_params)
        DGP_sigma <- DGP_fn_sigma(DGP_x, DGP_params)
        crit_val <- qnorm(prob)
        DGP_TI_upper <- DGP_mu + crit_val * DGP_sigma
        DGP_TI_lower <- DGP_mu - crit_val * DGP_sigma
      }
    }
  }
  
  # Setting up plot
  plt <- ggplot(data = plot_input_data, aes(x = x)) +
    xlab("z") +
    ylab(expression(hat(mu))) +
    scale_color_manual(values = color,
                       breaks = spline_type) +
    scale_linetype_manual(values = rep("dashed", 3),
                          breaks = spline_type,
                          label = CI_label) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5),
      legend.spacing = unit(5, 'pt'),
      legend.margin = margin(t = 0, b = 0, unit = 'pt'),
      legend.position = ifelse(legend, "bottom", "none"),
      legend.title = element_blank()
    )
  
  # add data
  if (show_data == TRUE) {
    plt <- plt +
      geom_point(aes(y = f), alpha = 0.4)
  }
  
  # add DGP
  if (show_DGP == TRUE) {
    plt <-
      plt +
      geom_function(
        fun = DGP_fn_mu,
        args = list(DGP_params),
        linewidth = 1.2,
        aes(color  = "DGP")
      ) +
      ggtitle("Data generating process") +
      ylab(expression(mu))
    
    if (CI == TRUE) {
      plt <- plt +
        geom_ribbon(
          aes(
            y = DGP_mu,
            ymin = DGP_TI_lower,
            ymax = DGP_TI_upper,
            linetype = spline_type[3]
          ),
          fill = color[3],
          color = color[3],
          alpha = CI_alpha,
          outline.type = "both",
          data = data.frame(x = DGP_x, y = DGP_mu)
        )
    }
  }
  
  # Add B-Spline curve
  if (show_B == TRUE) {
    plt <- plt +
      geom_line(aes(y = B_mu_hat, color = spline_type[1]), linewidth = 1.2) +
      ggtitle("B-Spline") +
      guides(linetype = guide_legend(order = 2),
             color = guide_legend(order = 1))
    
    # Add B-Spline CI to plot
    if (CI == TRUE) {
      plt <- plt +
        geom_ribbon(
          aes(
            y = B_mu_hat,
            ymin = B_CI_lower,
            ymax = B_CI_upper,
            linetype = spline_type[1]
          ),
          fill = color[1],
          color = color[1],
          alpha = CI_alpha,
          outline.type = "both"
        )
    }
    
  }
  
  # Add P-Spline curve
  if (show_P == TRUE) {
    plt <- plt +
      geom_line(aes(y = P_mu_hat, color = spline_type[2]), linewidth = 1.2) +
      ggtitle("P-Spline") +
      guides(linetype = guide_legend(order = 2),
             color = guide_legend(order = 1))
    
    # Add P-Spline CI to plot
    if (CI == TRUE) {
      plt <- plt +
        geom_ribbon(
          aes(
            y = P_mu_hat,
            ymin = P_CI_lower,
            ymax = P_CI_upper,
            linetype = spline_type[2]
          ),
          fill = color[2],
          color = color[2],
          alpha = CI_alpha,
          outline.type = "both"
        )
    }
  }
  
  # Adding conditional legends and titles
  if (show_B == TRUE & show_P == TRUE) {
    plt <- plt +
      ggtitle("B-Spline and P-Spline") +
      guides(linetype = guide_legend(
        order = 2,
        override.aes = list(
          color = c(color[1], color[2]),
          fill = c(color[1], color[2])
        )
      ),
      color = guide_legend(order = 1))
    
  }
  if (show_B == TRUE & show_DGP == TRUE) {
    plt <- plt +
      ggtitle("B-Spline and underlying DGP") +
      guides(linetype = guide_legend(
        order = 2,
        override.aes =
          list(
            color = c(color[1], color[3]),
            fill = c(color[1], color[3])
          )
      ),
      color = guide_legend(order = 1))
  }
  if (show_P == TRUE & show_DGP == TRUE) {
    plt <- plt +
      ggtitle("P-Spline and underlying DGP") +
      guides(linetype = guide_legend(
        order = 2,
        override.aes =
          list(
            color = c(color[2], color[3]),
            fill = c(color[2], color[3])
          )
      ),
      color = guide_legend(order = 1))
  }
  if (show_B == TRUE & show_DGP == TRUE & show_P == TRUE) {
    plt <- plt +
      ggtitle("B-Spline, P-Spline and underlying DGP") +
      guides(linetype = guide_legend(
        order = 2,
        override.aes =
          list(color = color,
               fill = color)
      ),
      color = guide_legend(order = 1))
  }
  
  if (show_B == FALSE &
      show_DGP == FALSE & show_P == FALSE & show_data == TRUE) {
    plt <- plt +
      xlab("x") +
      ylab("y") +
      ggtitle("Data")
  }
  if (show_B == FALSE &
      show_DGP == TRUE & show_P == FALSE & show_data == TRUE) {
    plt <- plt +
      xlab("x") +
      ylab("y") +
      ggtitle("Data and underlying generating process")
  }
  
  # Adding note below plot
  if (legend == TRUE & (show_P | show_B)) {
    m <- basis_info$knots$m
    knots_arrangement <- basis_info$knots$knots_arrangement
    l <- basis_info$degree
    d <- basis_info$number_basis_functions

    caption_text <-
      substitute(
        "Note: The" ~ d ~ "underlying basis functions are of degree" ~
          l ~ "and based on" ~ m ~ knots_arrangement ~ "knots."
      )
    if (show_P) {
      lambda_mu_formatted <- sprintf("%.2f", lambda_mu)
      lambda_sigma_formatted <- sprintf("%.2f", lambda_sigma)
      caption_text <-
        substitute(
          caption_text ~ "Optimal penalization parameters:"
          ~ lambda[mu] ~ "=" ~ lambda_mu_formatted ~
            "and" ~ lambda[sigma] ~ "=" ~ lambda_sigma_formatted
        )
    }
    
    plt <-
      plt +
      labs(caption = caption_text) +
      theme(plot.caption = element_text(hjust = 0,
                                        size = 8))
    
  }
  return(plt)
}
