################################
# Testing
# Plot Functions
# for Basis matrix and Splines
################################

test_that("PlotBasisCurves() works", {
  #preparation
  data <-
    GenerateData(
      n = 500,
      randomness = TRUE,
      min = 0,
      max = 25,
      ordered = TRUE
    )
  z <- data$x
  y <- data$y
  
  a <- min(z) # left border; recommended to set min(z)
  b <- max(z) # right border; recommended to set max(z)
  m <- 30 # number of knots
  l <- 3 # degree of the Basis Functions
  
  # Creation of basis matrix: ----
  Z <- CreateBasis(z, a, b, m, l,
                   quantile_based = FALSE)
  
  #----------------------
  
  plt <- PlotBasisCurves(Z, legend = FALSE)
  
  ##CHECK OUTPUT
  expect_s3_class(plt, "ggplot")
  
  ##DIFFERENT INPUT
  
  #wrong input
  expect_error(PlotBasisCurves(attributes(Z)$z))
  
  #legend difference
  expect_equal(class(plt), class(PlotBasisCurves(Z, legend = TRUE)))
  
})

test_that("PlotSplines() works", {
  #preparation
  data <-
    GenerateData(
      n = sample(0:800, 1),
      randomness = TRUE,
      min = 0,
      max = 25,
      ordered = TRUE
    )
  z <- data$x
  y <- data$y
  
  a <- min(z) # left border; recommended to set min(z)
  b <- max(z) # right border; recommended to set max(z)
  m <- 30 # number of knots
  l <- 3 # degree of the Basis Functions
  
  # Creation of basis matrix: ----
  Z <- CreateBasis(z, a, b, m, l,
                   quantile_based = FALSE)
  
  #----------------------
  
  expect_error(
    PlotSplines(
      model1 = NULL,
      model2 = NULL,
      CI = TRUE,
      level = 0.95,
      legend = TRUE,
      show_B = TRUE,
      show_P = TRUE,
      show_DGP = FALSE,
      show_data = TRUE,
      data = NULL
    )
  )
  
  #----------------------
  ###DATA PLOTTING
  
  
  plt <- PlotSplines(data = data)
  expect_s3_class(plt, "ggplot")
  
  #show_data = FALSE
  expect_error(PlotSplines(data = data, show_data = FALSE))
  expect_silent(PlotSplines(
    data = data,
    show_B = FALSE,
    show_P = FALSE
  ))
  expect_silent(PlotSplines(
    data = data,
    show_B = TRUE,
    show_P = FALSE
  ))
  expect_silent(PlotSplines(
    data = data,
    show_B = FALSE,
    show_P = TRUE
  ))
  expect_silent(PlotSplines(
    data = data,
    show_B = TRUE,
    show_P = TRUE
  ))
  expect_equal(
    PlotSplines(
      data = data,
      show_B = FALSE,
      show_P = FALSE
    ),
    expect_equal(
      PlotSplines(
        data = data,
        show_B = FALSE,
        show_P = TRUE
      ),
      expect_equal(
        PlotSplines(
          data = data,
          show_B = TRUE,
          show_P = TRUE
        ),
        PlotSplines(
          data = data,
          show_B = TRUE,
          show_P = FALSE
        )
      )
    )
  )
  
  
  #-----------###SPLINE AND DGP PLOTTING----
  
  modelB <-
    suppressWarnings(
      EstimateSplines(
        z,
        y,
        knots = m,
        degree = l,
        quantile_based = FALSE,
        spline_type = "B"
      )
    )
  
  modelP <-
    suppressWarnings(
      EstimateSplines(
        z,
        y,
        knots = m,
        degree = l,
        quantile_based = FALSE,
        spline_type = "P",
        init_method = "lmls",
        lambda_criterion = "GAIC",
        trace = FALSE
      ) 
    )
    
  
  #----DGP with data----
  
  expect_error(
    PlotSplines(
      model1 = modelB,
      model2 = modelP,
      show_DGP = TRUE,
      show_data = FALSE,
      data = NULL
    )
  )
  
  #----class check and title check----
  #no data, B- and P-Spline
  plt_B_P <- PlotSplines(
    model1 = modelB,
    model2 = modelP,
    CI = TRUE,
    level = 0.95,
    legend = TRUE,
    show_B = TRUE,
    show_P = TRUE,
    show_DGP = FALSE,
    show_data = FALSE,
    data = NULL
  )
  
  expect_s3_class(plt_B_P, "ggplot")
  expect_equal(plt_B_P$labels$title, "B-Spline and P-Spline")
  
  #data, B and P-Spline, DGP
  plt_B_P_DGP <-
    PlotSplines(
      model1 = modelB,
      model2 = modelP,
      CI = TRUE,
      level = 0.95,
      legend = TRUE,
      show_B = TRUE,
      show_P = TRUE,
      show_DGP = TRUE,
      show_data = TRUE,
      data = data
    )
  
  expect_s3_class(plt_B_P_DGP, "ggplot")
  expect_equal(plt_B_P_DGP$labels$title,
               "B-Spline, P-Spline and underlying DGP")
  
  #data, P-Spline, DGP
  plt_P_DGP <-
    PlotSplines(
      model1 = modelB,
      model2 = modelP,
      CI = TRUE,
      level = 0.95,
      legend = TRUE,
      show_B = FALSE,
      show_P = TRUE,
      show_DGP = TRUE,
      show_data = TRUE,
      data = data
    )
  
  expect_s3_class(plt_P_DGP, "ggplot")
  expect_equal(plt_P_DGP$labels$title, "P-Spline and underlying DGP")
  
  #data, B-Spline, DGP
  plt_B_DGP <-
    PlotSplines(
      model1 = modelB,
      model2 = modelP,
      CI = TRUE,
      level = 0.95,
      legend = TRUE,
      show_B = TRUE,
      show_P = FALSE,
      show_DGP = TRUE,
      show_data = TRUE,
      data = data
    )
  
  expect_s3_class(plt_B_DGP, "ggplot")
  expect_equal(plt_B_DGP$labels$title, "B-Spline and underlying DGP")
  
  #data, DGP
  plt_DGP <- PlotSplines(
    model1 = modelB,
    model2 = modelP,
    CI = FALSE,
    level = 0.95,
    legend = TRUE,
    show_B = FALSE,
    show_P = FALSE,
    show_DGP = TRUE,
    show_data = TRUE,
    data = data
  )
  
  expect_s3_class(plt_DGP, "ggplot")
  expect_equal(plt_DGP$labels$title,
               "Data and underlying generating process")
  
  #data, B- and P-Spline, DGP
  plt_B_P_DGP_nodata <-
    PlotSplines(
      model1 = modelB,
      model2 = modelP,
      CI = TRUE,
      level = 0.95,
      legend = TRUE,
      show_B = TRUE,
      show_P = TRUE,
      show_DGP = TRUE,
      show_data = FALSE,
      data = data
    )
  
  expect_s3_class(plt_B_P_DGP_nodata, "ggplot")
  expect_equal(plt_B_P_DGP_nodata$labels$title,
               "B-Spline, P-Spline and underlying DGP")
  
  
  
  #----axis description----
  
  check_PlotSpline <-
    function(model1 = modelB,
             model2 = modelP,
             CI = TRUE,
             level = 0.95,
             legend = TRUE,
             show_B = TRUE,
             show_P = TRUE,
             show_DGP = FALSE,
             show_data = FALSE,
             data = NULL) {
      return(
        PlotSplines(
          model1,
          model2,
          CI,
          level,
          legend,
          show_B,
          show_P,
          show_DGP,
          show_data,
          data
        )
      )
    }
  
  expect_equal(check_PlotSpline()$labels$x, "z")
  
  expect_equal(check_PlotSpline(
    data = data,
    show_data = TRUE,
    show_B = FALSE,
    show_P = FALSE
  )$labels$x,
  "x")
  
  check_PlotSpline(level = 0.1)
  
  #---CI description----
  
  expect_equal(check_PlotSpline(level = 0.4)$scales$scales[[2]]$labels,
               c("40% CI", "40% CI", "40% TI"))
  expect_equal(check_PlotSpline(level = 0.1)$scales$scales[[2]]$labels,
               c("10% CI", "10% CI", "10% TI"))
  expect_equal(
    check_PlotSpline(level = 0.343)$scales$scales[[2]]$labels,
    c("34.3% CI", "34.3% CI", "34.3% TI")
  )
  expect_equal(check_PlotSpline()$scales$scales[[2]]$labels,
               c("95% CI", "95% CI", "95% TI"))
})
