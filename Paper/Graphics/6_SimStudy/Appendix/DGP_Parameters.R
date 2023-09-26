library(asp23pSpline)
library(ggplot2)
library(cowplot)
library(ggpubr)
library(grid)
library(gridExtra)
library(kableExtra)
library(xtable)

dgp_parameters_simstudy <- data.frame(matrix(NA, ncol = 8))
colnames(dgp_parameters_simstudy) <- c("a", "b", "c", "d", "e", "f", "g", "h")
plots <- list()

# Filter functions:
selected_functions <- c(1, 5, 6, 9, 10)

i <- 1
for(func in selected_functions) {
  set.seed(func)
  dgp_parameters_simstudy[i, ] <- asp23pSpline:::GenerateParameter()
  
  data <- GenerateData(x = seq(0, 25, 0.01), params = as.numeric(dgp_parameters_simstudy[i, ]))
  plots[[i]] <- 
    PlotSplines(data, show_data = FALSE, show_DGP = TRUE, legend = FALSE) +
    labs(y = "y",
         title = ""
    )
  i <- i + 1
}

rownames(dgp_parameters_simstudy) <- paste("Function", seq_along(selected_functions))
dgp_parameters_simstudy



# Create grid with plots of the DGP from our Simulation Study
empty_plot <-
  ggplot() + theme_void()

row1 <- 
  ggarrange(
    plotlist = plots[1:3],
    nrow = 1
  )

row2 <- 
  ggarrange(
    plotlist = list(empty_plot, plots[[4]], plots[[5]], empty_plot),
    widths = c(0.5, 1, 1, 0.5),
    nrow = 1
  )

plot_grid <-
  ggarrange(
    row1,
    row2,
    nrow = 2
  )
plot_grid

ggsave("./Paper/Graphics/6_SimStudy/Appendix/SimStudy_DGP.png", bg = "white", units = "in", width = 6, height = 4)


# Give out latex table with parameter values
print(xtable(dgp_parameters_simstudy, type = "latex"))
