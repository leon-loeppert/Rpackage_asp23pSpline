PlotSplines_Paper <- 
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
    spline_type <- c("B-Spline", "P-Spline", "Data generating process")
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
      CI_alpha <- 0.05
    }
    
    CI_label <- 
      c(rep(paste0(level * 100, "% Confidence Interval"), 2), paste0(level * 100, "% Tolerance Interval"))
    
    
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
          aes(color  = "Data generating process")
        ) +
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
        ylab("y")
    }
    if (!show_B &
        show_DGP & !show_P & show_data) {
      plt <- plt +
        xlab("x") +
        ylab("y")
    }
    return(plt)
  }
