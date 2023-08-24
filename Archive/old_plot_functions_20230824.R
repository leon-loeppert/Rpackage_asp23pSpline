#' PlotEstimatedRealSpline
#'
#' Create a plot which compares the estimated P-Spline and the real function which is the base for the data 
#'
#' @param data the data which should be estimated through a Spline
#' @param estimated_data the estimated Spline
#' @param real_function_data the true function which is the base for the data
#' @return a plot which compares the Spline and the true function
#' @examples
#' PlotEstimatedRealSpline (Z, y, estimated_data, real_function_data)
#' Create a plot which compares the estimated P-Spline and the real function which is the base for the data 
PlotEstimatedRealSpline <- function(data,estimated_data,real_function_data) {
  
  ggplot(data = data, aes(x = x, y = y)) +
    geom_point(alpha = 0.8) +
    #ggtitle("") +
    #labs(subtitle = "Estimated P-Spline (red) and real underlying function (green)") +
    
    geom_line(data = estimated_data, aes (x = x, y = B_est ), color = "red", linewidth = 1.2) +
    geom_line(data = estimated_data, aes (x = x, y = real), color = "forestgreen" , linewidth = 1.2) +
    
    theme(legend.position="top", plot.subtitle = element_text(hjust = 0.5)) +
    
    xlab("z") +
    ylab(expression(hat(f)*"(z)")) +
    ggtitle(paste0("B-Spline and P-Spline (penalty parameter = ", round(lambda, 2), ")")) +
    scale_color_manual(values=c("forestgreen", "red")) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5),
          legend.spacing = unit(5, 'pt'),
          legend.margin = margin(t = 0, b = 0, unit = 'pt'),
          legend.position = ifelse(legend, "bottom", "none"),
          legend.title = element_blank()
    ) 
  
}


#' PlotSpline
#'
#' Create a plot for the B- or P-Spline 
#'
#' @param input "SplineEstimation" object for B-Spline and f_hat for P-Spline. Attributes of these objects are important (später soll auch p-Spline ein SplineEstimation object sein)
#' @param CI binary value if CI should be displayed
#' @param level the level [0,1] of the CI 
#' @param input_type description which type the input is ("full_estimation", "prediction")
#' @param legend binary value if th legend should be displayed
#' @return a plot of the B- or P-Spline with or without CI
#' @examples
#' PlotSpline (B_estimation)
# Create a plot for the B- or P-Splinew with possible CI
PlotSpline <- function(estimation, CI = TRUE, level = 0.95, legend = TRUE) {
  
  # Input validation
  if(class(estimation) != "SplineEstimation"){ 
    stop("Input object must be of class \"SplineEstimation\".")
  }
  
  f_hat <- estimation$fitted$location
  z <- estimation$data$z
  f <- estimation$data$y
  
  spline_type <- estimation$type
  basis_info <- attributes(estimation$basis_matrix)
  l <- basis_info$degree
  m <- basis_info$knots 
  # @ Sachen wie l, m, lambda_mu, lambda_sigma noch als Textzeile unter legende
  # @ sowas wie Note: Spline is calculated with ...
  # @ lambda ist in P_estimation output
  
  
  # P-Spline specific parameters
  if(spline_type == "P-Spline"){
    penalized <- TRUE
    lambda_mu <- estimation$penalization_parameters$location
    lambda_sigma <- estimation$penalization_parameters$scale
  } else {
    penalized <- FALSE
  }
  
  # Initializing plot data
  plot_input_data <- data.frame(x = z, f = f, f_hat = f_hat)
  
  # Conditional title and color
  title <- ifelse(penalized, "P-Spline", "B-Spline")
  color <- ifelse(penalized, "red", "dodgerblue2")
  
  # Plot with CI
  if(CI == TRUE){
    
    # Calculating CI borders
    if(spline_type == "P-Spline") {
      df <- estimation$effective_df    
    } else if (spline_type == "B-Spline") {
      df <- estimation$df
    }
    prob <- (1 + level) / 2
    t <- qt(prob, df) # @ Anzahl Freiheitsgrade bei p-Spline anders? trS
    
    sigma <- estimation$fitted$scale
    plot_input_data$CI_lower <- f_hat - t * sigma
    plot_input_data$CI_upper <- f_hat + t * sigma
    
    CI_label <- paste0(level*100, "% confidence interval")
    CI_alpha <- 0.1
  }
  
  # Plot without CI
  plt <- ggplot(data = plot_data, aes(x=x)) +
    geom_point(aes(y = f), alpha = 0.4) +
    geom_line(aes(y = f_hat, color = spline_type), linewidth = 1.2) +
    xlab("z") +
    ylab(expression(hat(f)*"(z)")) +
    ggtitle(title) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5),
      legend.spacing = unit(5, 'pt'),
      legend.margin = margin(t = 0, b = 0, unit = 'pt'),
      legend.position = ifelse(legend, "bottom", "none"),
      legend.title = element_blank()
    ) +
    scale_linetype_manual(values = "dashed") +
    scale_color_manual(values = color) +
    guides(colour = guide_legend(order = 1), 
           linetype = guide_legend(order = 2))
  
  # Plot with CI
  if(CI == TRUE){
    
    plt <- 
      plt +
      geom_ribbon(aes(y = f_hat, ymin = CI_lower, ymax = CI_upper, linetype = CI_label), 
                  alpha = CI_alpha, color = color, fill = color, outline.type = "both")
    
  }
  
  return(plt)
}

#' PlotData
#'
#' Create a plot for the data
#'
#' @param data the data to plot 
#' @return a ggplot for the data
#' @examples
#' PlotData (z, y)
# Create a plot for the data
PlotData <- function(z, y) {
  
  ggplot() +
    geom_point(aes(x = z, y = y), alpha = 0.8) +
    xlab("z") +
    ylab("y") +
    ggtitle(paste("Data")) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
}