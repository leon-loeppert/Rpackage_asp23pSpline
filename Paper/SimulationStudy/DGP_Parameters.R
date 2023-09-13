library(asp23pSpline)
library(grid)
library(gridExtra)
library(kableExtra)
library(xtable)

dgp_parameters_simstudy <- data.frame(matrix(NA, ncol = 8))
colnames(dgp_parameters_simstudy) <- c("a", "b", "c", "d", "e", "f", "g", "h")
plots <- list()
for(func in 1:10) {
  set.seed(func)
  dgp_parameters_simstudy[func, ] <- asp23pSpline:::GenerateParameter()
  
  data <- GenerateData(x = seq(0, 25, 0.01), params = as.numeric(dgp_parameters_simstudy[func, ]))
  plots[[func]] <- 
    PlotSplines(data, show_data = FALSE, show_DGP = TRUE, legend = FALSE) +
    labs(y = "y",
         title = ""
    )
}
rownames(dgp_parameters_simstudy) <- paste("Function", seq(1, 10))
dgp_parameters_simstudy



# Create grid with 10 plots of the DGP from our Simulation Study
empty_plot <-
  ggplot() + theme_void()
plots <- append(append(plots, list(empty_plot), after = 9), list(empty_plot))

grid.arrange(
  grobs = plots,
  ncol = 3#,
  #top = textGrob("Data generating processes", gp = gpar(fontsize = 16))
)


# Give out latex table with parameter values
print(xtable(dgp_parameters_simstudy, type = "latex"))
