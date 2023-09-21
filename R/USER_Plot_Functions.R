################################
# Plot Functions
# for Basis matrix and Splines
################################

#' Plot the basis curves of basis matrix object
#'
#' @description
#' Plots all basis functions of a basis matrix \eqn{\bold{Z}}. This can either be an 
#' untransformed, weighted, or weighted and penalized basis matrix. The dashed vertical lines represents the knot positions.
#' 
#' @param Z basis matrix object. This is either manually calculated by \code{CreateBasis()}
#' or can be extracted from the model output of \code{EstimateSplines()}: e.g., \code{model$basis_matrix$Z} or \code{model$weighted_basis$location}.
#' @param legend logical. Should a legend be shown? Need to be \code{FALSE} if you want to plot another \code{ggplot2} layer onto this plot.
#' @return A \code{ggplot2} object showing the \eqn{d} basis functions of a basis matrix \code{Z} in different colors. 
#' The title and caption contain information about possible transformations that have been applied as well as the knots and degree of the basis function.
#' @import cowplot
#' @references Fahrmeir, L., Kneib, T., Lang, S., & Marx, B. (2013). Regression: Models, Methods and Applications. SpringerLink Bücher. Berlin, Heidelberg: Springer.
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
#'     penalized = FALSE,
#'     knots = 30, 
#'     degree = 3,
#'     trace = FALSE
#'     )
#' # Plot weighted basis functions for location
#' Z_weighted_loc <- modelB$weighted_basis$location
#' PlotBasisCurves(Z_weighted_loc)
#' @import ggplot2 
#' @import cowplot
#' @export PlotBasisCurves
PlotBasisCurves <- function(Z, legend = FALSE) {
  
  # Internal use for our paper only:
    # when legend = "paper" the "Note" below the plot is removed as well
  if (legend == "paper") {
    paper_indicator <- TRUE
    legend <- FALSE
  } else {
    paper_indicator <- FALSE
  }
 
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
    geom_line(show.legend = legend, lwd = 1) +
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
      paste("Basis functions"),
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
  
  # Creating "Note" below the plot
  if(!paper_indicator) {
    
    plt <- plt + theme(plot.margin = unit(c(1,1,1.8,1), "lines"))
    plt <- 
      ggdraw(plt) +
      draw_label(
        substitute(
          italic(paste("Note:")) ~
            "There are" ~ d ~ "basis functions of degree" ~ l ~ "based on" ~ m ~ knots_arrangement ~ "knots."
        ),
        x = 0.090, y = 0.035, size = 8, hjust = 0, vjust = 0
      ) 
    
    if(basis_type == "weighted and penalized") {
      opt_lambda <- attrZ$penalization_parameter
      opt_lambda_formatted <- sprintf("%.2f", opt_lambda)
      
      plt <-
        plt + 
        draw_label(
          substitute(
            "         The dashed vertical lines represent the knot's positions. Optimal penalization parameter:" 
            ~lambda~ "=" ~opt_lambda_formatted),
          x = 0.090, y = 0.01, size = 8, hjust = 0, vjust = 0
        )
    } else {
      plt <- 
        plt +
        draw_label(
          substitute("         The dashed vertical lines represent the knot's positions."),
          x = 0.090, y = 0.01, size = 8, hjust = 0, vjust = 0
        )
    } 
  }
  return(plt)
}


#' Plot Splines, DGP, and data
#'
#' @description
#' Plot location and scale of B- and P-Splines as well as the generated data, and optionally the data generating process (\emph{DGP}).
#' Implements the calculation of confidence intervals around the mean.
#' Useful for comparison of the fitted values for location and scale between B- and P-Splines.
#' Can also be used for a graphical assessment of the P-Spline optimization algorithm by comparing the estimated Spline with its underlying data generating process. Titles and legend adjust automatically depending on the chosen input arguments.
#' @param ... fitted Spline model object of class \code{SplineEstimation} or data frame only. Models can either be one of B- or P-Spline or both but spline types must differ.
#' Data frame object generated by the \code{GenerateData()} function must be provided if \code{SplineEstimation} input is not. Useful if you are solely interested in plotting the data and/or the DGP.
#' @param CI logical. Should confidence intervals (\emph{CI}) be shown in the plot? For the DGP this corresponds to its tolerance interval (\emph{TI}). 
#' @param level number in the interval [0, 1] which describes the confidence level \eqn{1-\alpha} used for calculating quantiles from the t-distribution that are needed to construct confidence intervals.
#' @param legend logical. Should the legend be displayed?
#' @param show_fit logical. Should the fitted line(s) for the provided model(s) be shown?
#' @param show_DGP logical. Should the underlying DGP be shown? Only works when object of class \code{SplineEstimation} or data from the \code{GenerateData()} function is entered since the DGP is known here.
#' @param show_data logical. Should the data points be visualized?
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
#'   penalized = FALSE,
#'   trace = FALSE
#'   )
#' # Plot location and scale from B-Spline estimation
#' PlotSplines(
#'   modelB,
#'   CI = TRUE
#'   )
#' # Estimate P-Spline
#' modelP <-
#'   EstimateSplines(
#'     x = data$x,
#'     y = data$y,
#'     penalized = TRUE,
#'     trace = FALSE
#'   )
#' # Plot location and scale from P-Spline estimation
#' PlotSplines(
#'   modelP,
#'   CI = TRUE
#'  )
#' # Compare B- and P-Spline in one plot
#' PlotSplines(
#'   modelB,
#'   modelP,
#'   CI = TRUE
#' )
#' # Show data generating process + tolerance interval (= TI)
#' PlotSplines(
#'   data,
#'   CI = TRUE,
#'   show_DGP = TRUE,
#'   show_data = FALSE
#' )
#' # Compare location and scale of estimated B-Spline with DGP + TI
#' PlotSplines(
#'   modelB,
#'   CI = TRUE,
#'   show_DGP = TRUE
#' )
#' # Compare location and scale of estimated P-Spline with DGP + TI
#' PlotSplines(
#'   modelP,
#'   CI = TRUE,
#'   show_DGP = TRUE
#' )
#' 
#' @import stats
#' @import cowplot
#' @export PlotSplines
PlotSplines <- 
  function(
    ...,
    CI = TRUE,
    level = 0.95,
    legend = TRUE,
    show_fit = TRUE,
    show_DGP = FALSE,
    show_data = TRUE
    ) {

    # Internal use for our paper only:
    # when legend = "paper" the "Note" below the plot is removed as well
    if (legend == "paper") {
      paper_indicator <- TRUE
      legend <- FALSE
    } else {
      paper_indicator <- FALSE
    }
    
    # Identify which inputs are specified by the user:
    model1 <- NULL
    model2 <- NULL
    data <- NULL
    inputs <- list(...) 
    n_inputs <- length(inputs)
    if(n_inputs > 3) {
      warning("The maximum of inputs to be plotted is 3, i.e., two models and one data frame. Only the first three arguments will be considered for plotting.")
      inputs <- inputs[1:3]
    }
    input_classes <- sapply(inputs, class)
    # Identify data
    select_data <- ifelse(input_classes == "data.frame", TRUE, FALSE)
    if(sum(select_data) > 1) {
      stop("Only one data frame possible.") 
    } else if (sum(select_data) == 1) {
      data <- inputs[select_data][[1]]
    }
    # Identify models
    select_models <- ifelse(input_classes == "SplineEstimation", TRUE, FALSE)
    models <- inputs[select_models]
    if(length(models) == 1) {
      model1 <- models[1][[1]]
    } else if (length(models) == 2) {
      model1 <- models[1][[1]]
      model2 <- models[2][[1]]
    } else if(length(models) > 2) {
      stop("No more than two models can be passed to the function.")
    }

    # Input validation
    if(!is.null(model1) & !is.null(model2)) {
      if((model1$type == model2$type)) {
        stop("Model inputs must differ in Spline type.")
      }
    }
      
    # Setting up models and parameters
    modelB <- NULL
    modelP <- NULL
    show_B <- FALSE
    show_P <- FALSE
  
    # Check if input model is B- or P-Spline, respectively.  
    # If corresponding input is provided, graph is shown
    if(!is.null(model1)) {
      if(model1$type == "B-Spline") {
        modelB <- model1
        show_B <- TRUE
      } else {
        modelP <- model1
        show_P <- TRUE
      }
    }
    if(!is.null(model2)) {
      if(model2$type == "B-Spline") {
        modelB <- model2
        show_B <- TRUE
      } else {
        modelP <- model2
        show_P <- TRUE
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
  
    
    # Initializing plot data
    if (!is.null(data) & show_B == FALSE & show_P == FALSE) {
      x <- data$x
      f <- data$y
      plot_input_data <- data.frame(x = x, f = f)
    }
    if (show_B) {
      B_mu_hat <- modelB$fitted$location
      data <- modelB$data
      x <- data$x
      f <- data$y
      plot_input_data <- data.frame(x = x, f = f)
      plot_input_data$B_mu_hat <- B_mu_hat
      
      basis_info_B <- modelB$basis_matrix
      type <- "B-Spline"
    }
    if (show_P) {
      P_mu_hat <- modelP$fitted$location
      data <- modelP$data
      attr(data, "DGP_parameters") <- attributes(modelP$data)$DGP_parameters
      x <- data$x
      f <- data$y
      plot_input_data <- data.frame(x = x, f = f)
      plot_input_data$P_mu_hat <- P_mu_hat
      
      lambda_mu <- modelP$penalization_parameters$location
      lambda_sigma <- modelP$penalization_parameters$scale
      
      basis_info_P <- modelP$basis_matrix
      type <- "P-Spline"
    }
    if(xor(show_B, show_P)) {
      basis_info <- get(ls(pattern = "^basis"))
    }
    
    if(!show_fit) {
      show_B <- FALSE
      show_P <- FALSE
    }
    
    
    if(show_data == FALSE & show_B == FALSE & show_P == FALSE & show_DGP == FALSE) {
      stop("Nothing to display. Plotting stopped.")
    }
    
    n <- length(x)
    
    
    # Conditional title and color
    spline_type <- c("B-Spline", "P-Spline", "DGP")
    color <- c("dodgerblue2", "red", "black")
    
    # Plot with CI - Calculate CI
    if (CI) {
      prob <- (1 + level) / 2
      
      if (show_B) {
        # Calculating CI borders for B-Spline
        B_df <- modelB$df$residual
        B_t <- qt(prob, B_df)
        B_sigma_hat <- modelB$fitted$scale
        plot_input_data$B_CI_lower <- B_mu_hat - B_t * B_sigma_hat
        plot_input_data$B_CI_upper <- B_mu_hat + B_t * B_sigma_hat
      }
      
      if (show_P) {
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
          
          DGP_x <- seq(min(x), max(x), by = 0.01)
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
      xlab("x") +
      ylab("y") +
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
    if (show_data) {
      plt <- plt +
        geom_point(aes(y = f), alpha = 0.2)
    }
    
    # add DGP
    if (show_DGP) {
      plt <-
        plt +
        geom_function(
          fun = DGP_fn_mu,
          args = list(DGP_params),
          linewidth = 1.2,
          aes(color  = "DGP")
        ) +
        ggtitle("Data generating process") +
        xlab("x") + 
        ylab("y")
      
      if (CI) {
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
    if (show_B) {
      plt <- plt +
        geom_line(aes(y = B_mu_hat, color = spline_type[1]), linewidth = 1.2) +
        ggtitle(type) +
        guides(linetype = guide_legend(order = 2),
               color = guide_legend(order = 1))
      
      # Add B-Spline CI to plot
      if (CI) {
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
    if (show_P) {
      plt <- plt +
        geom_line(aes(y = P_mu_hat, color = spline_type[2]), linewidth = 1.2) +
        ggtitle(type) +
        guides(linetype = guide_legend(order = 2),
               color = guide_legend(order = 1))
      
      # Add P-Spline CI to plot
      if (CI) {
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
    if (show_B & show_P) {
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
    if (show_B & show_DGP) {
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
    if (show_P & show_DGP) {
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
    if (show_B & show_DGP & show_P) {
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
    
    if (!show_B &
        !show_DGP & !show_P & show_data) {
      plt <- plt +
        xlab("x") +
        ylab("y") +
        ggtitle("Data")
    }
    if (!show_B &
        show_DGP & !show_P & show_data) {
      plt <- plt +
        xlab("x") +
        ylab("y") +
        ggtitle("Data and underlying generating process")
    }
    
    # Adding note below plot via ggdraw (cowplot package)
    if(!paper_indicator) {
      if (legend & (show_B | show_P)) {
        plt <- plt + theme(plot.margin = unit(c(1,1,2.4,1), "lines"))
        ypos <- 0.04
        
        if (show_B & show_P) {
          m_B <- basis_info_B$knots$m
          m_P <- basis_info_P$knots$m
          knots_arrangement_B <- basis_info_B$knots$knots_arrangement
          knots_arrangement_P <- basis_info_P$knots$knots_arrangement
          l_B <- basis_info_B$degree
          l_P <- basis_info_P$degree
          d_B <- basis_info_B$number_basis_functions
          d_P <- basis_info_P$number_basis_functions
          
          lambda_mu_formatted <- sprintf("%.2f", lambda_mu)
          lambda_sigma_formatted <- sprintf("%.2f", lambda_sigma)
          
          plt <- ggdraw(plt) +
            draw_label(
              substitute(
                italic(paste("Note:")) ~
                  " The B-/P-Spline has" ~ d_B*"/"*d_P ~ "underlying basis functions of degree" ~ l_B*"/"*l_P ~ "and is based on" ~ m_B*"/"*m_P ~ knots_arrangement_B*"/"*knots_arrangement_P ~ "knots."
              ),
              x = 0.090, y = ypos, size = 8, hjust = 0, vjust = 0
            ) +
            draw_label(
              substitute(
                "          Optimal penalization parameters:" ~ lambda[mu] ~ "=" ~ lambda_mu_formatted ~
                  "and" ~ lambda[sigma] ~ "=" ~ lambda_sigma_formatted
              ),
              x = 0.090, y = ypos - 0.03, size = 8, hjust = 0, vjust = 0)
        } else {
          m <- basis_info$knots$m
          l <- basis_info$degree
          d <- basis_info$number_basis_functions
          knots_arrangement <- basis_info$knots$knots_arrangement
          
          plt <- ggdraw(plt) +
            draw_label(
              substitute(
                italic(paste("Note:")) ~ " The" ~
                  type ~ "has" ~ d ~ "underlying basis functions of degree" ~ l ~ "and is based on" ~ m ~ knots_arrangement ~ "knots."
              ),
              x = 0.090, y = ypos, size = 8, hjust = 0, vjust = 0
            )
          
          if(show_P) {
            lambda_mu_formatted <- sprintf("%.2f", lambda_mu)
            lambda_sigma_formatted <- sprintf("%.2f", lambda_sigma)
            plt <-
              plt +
              draw_label(
                substitute(
                  "          Optimal penalization parameters:" ~ lambda[mu] ~ "=" ~ lambda_mu_formatted ~
                    "and" ~ lambda[sigma] ~ "=" ~ lambda_sigma_formatted
                ),
                x = 0.090, y = ypos - 0.03, size = 8, hjust = 0, vjust = 0)
          }
        }
      } 
    }
    return(plt)
  }
