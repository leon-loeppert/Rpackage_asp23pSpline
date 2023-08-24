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

#' PlotBasisCurves

# @add me


# Create a plot for the data
PlotBasisCurves <- function(Z, legend = FALSE) {

  d <- attributes(Z)$number_basis_functions
  l <- attributes(Z)$degree
  m <- attributes(Z)$knots
  z <- attributes(Z)$z
  n <- attributes(Z)$n
  knots_vec <- attributes(Z)$knots_vec
  type_plot <- attributes(Z)$transformations
  
  df <- data.frame(x = rep(z, times = d), y = c(Z), element = rep(1:d, each = n))
  
  ggplot(df, aes(x = x, y = y, color = factor(element))) +
    geom_line(show.legend = legend) +
    geom_vline(xintercept = knots_vec, lty = 2, col = "grey", linewidth = 0.4) +
    xlab("z") +
    ylab("B(z)") +
    labs(color = "Basis Function") +
    ggtitle(ifelse(type_plot == "none", 
                   paste("Basis functions of degree", l, "and with", m, "knots"),
                   ifelse(type_plot == "weighted", 
                          paste("Weighted basis functions"),
                          paste("Penalized weighted basis functions")))) +
    ## @ Bei weighted und Penalized Sachen wie l, m, lambda_mu, lambda_sigma ggf. lieber als Textzeile unter Plot?
    # @Es get vor allem auch um lambda; sonst Titel zu lang

    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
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
  
  attr_input <- attributes(estimation)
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
  plot_data <- data.frame(x = z, f = f, f_hat = f_hat)
  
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
    plot_data$CI_lower <- f_hat - t * sigma
    plot_data$CI_upper <- f_hat + t * sigma
    
    CI_label <- paste0(level*100, "% confidence interval")
    CI_alpha <- 0.1
  }
  
  # Plot without CI
  plt <- ggplot(data = plot_data, aes(x=x)) +
    geom_point(aes(y = f), alpha = 0.8) +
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



#' PlotSplineCompare
#'
#' Create a plot which compares the B- or P-Spline 
#'
#' @param z 
#' @param y
#' @param B_estimation B-Spline estimation object of class "SplineEstimation"
#' @param P_estimation P-Spline estimation object of class "SplineEstimation"
#' @return a plot of the B- or P-Spline 
#' @examples
#' PlotSplineCompare (z, y, B_estimation, P_estimation)
#' Create a plot which compares the B- or P-Spline 
PlotSplineCompare <- function(B_estimation, P_estimation, 
                              CI = TRUE, level = 0.95, 
                              legend = TRUE) {
  
  # Input validation
  if((class(B_estimation) != "SplineEstimation") | (class(P_estimation) != "SplineEstimation")){ 
    stop("Input object must be of class \"SplineEstimation\".")
  }
  
  P_f_hat <- P_estimation$fitted$location
  B_f_hat <- B_estimation$fitted$location
  z <- B_estimation$data$z
  f <- B_estimation$data$y
  
  attr_input <- attributes(B_estimation)
  basis_info <- attributes(B_estimation$basis_matrix)
  l <- basis_info$degree
  m <- basis_info$knots 
  # @ Sachen wie l, m, lambda_mu, lambda_sigma noch als Textzeile unter legende
  # @ sowas wie Note: Spline is calculated with ...
  
  
  # Initializing plot data
  plot_data <- data.frame(x = z, f = f, 
                          B_f_hat = B_f_hat, P_f_hat = P_f_hat)
  
  # Conditional title and color
  spline_type <- c("P-Spline", "B-Spline")
  color <- c("dodgerblue2", "red")
  
  # Plot with CI
  if(CI == TRUE){
    
    prob <- (1 + level) / 2
    
    # Calculating CI borders for B-Spline
    B_df <- B_estimation$df
    B_t <- qt(prob, B_df)
    B_sigma <- B_estimation$fitted$scale
    plot_data$B_CI_lower <- B_f_hat - B_t * B_sigma
    plot_data$B_CI_upper <- B_f_hat + B_t * B_sigma
    
    # Calculating CI borders for P-Spline
    P_df <- P_estimation$effective_df    
    P_t <- qt(prob, P_df) 
    P_sigma <- P_estimation$fitted$scale
    plot_data$P_CI_lower <- P_f_hat - P_t * P_sigma
    plot_data$P_CI_upper <- P_f_hat + P_t * P_sigma
    
    CI_label <- rep(paste0(level*100, "% confidence interval"), 2)
    CI_alpha <- 0.1
  }
  
  # Plot without CI
  plt <- ggplot(data = plot_data, aes(x = x)) +
    geom_point(aes(y = f), alpha = 0.8) +
    geom_line(aes(y = B_f_hat, color = spline_type[2]), linewidth = 1.2) + 
    geom_line(aes(y = P_f_hat, color = spline_type[1]), linewidth = 1.2) +
    xlab("z") +
    ylab(expression(hat(f)*"(z)")) +
    ggtitle("B-Spline and P-Spline") + 
    scale_color_manual(values=color) + 
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5),
          legend.spacing = unit(5, 'pt'),
          legend.margin = margin(t = 0, b = 0, unit = 'pt'),
          legend.position = ifelse(legend, "bottom", "none"),
          legend.title = element_blank()
          ) 
  
  if(CI == TRUE){
    
    plt <- 
      plt +
      geom_ribbon(aes(y = B_f_hat, ymin = B_CI_lower, ymax = B_CI_upper, 
                      linetype = CI_label[1]), fill = color[1], color = color[1], 
                  alpha = CI_alpha, outline.type = "both") +
      
      geom_ribbon(aes(y = P_f_hat, ymin = P_CI_lower, ymax = P_CI_upper, linetype = "P"), 
                  fill = color[2], color = color[2], alpha = CI_alpha, outline.type = "both") +
      
      scale_linetype_manual(values = rep("dashed", 2),
                            label = CI_label) +
      guides(linetype = guide_legend(order = 2, override.aes = list(color = color, fill = color)), # P-Spline 
             color = guide_legend(order = 1)) # B-Spline
      
    
  }
  
  return(plt)
}




# @ Laura:
# @is the following function correct?? noch nicht ganz ausgereift. Sowas wie ggtitle und so.
# @ real function data muss durch GenerateData() vorher geschätzt werden mit randomness = FALSE und z vector als input
# @ ifelse() Bedingung implementieren, die checkt ob es ein B-Spline oder P-Spline f_hat input ist.
# @diese Information findest du in den attributes von f_hat
# die z und y einzeln übergeben. Begründung siehe weiter oben irgendwann mal

# @ Laura, da sich viel geändert hat, würde ich einfach den PlotSpline von oben anpassen; mit einem input argument für die Parameter a,b,c,d...
# @ Dann die GenerateData mit randomness = FALSE integrieren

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


