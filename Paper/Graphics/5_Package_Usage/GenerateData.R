# Implementation: GenerateData()
library(asp23pSpline)
library(cowplot)
library(ggpubr)
source("./Paper/Graphics/PlotSplines_Paper.R")

set.seed(860)

data1 <- GenerateData(n = 500, min = 0, max = 25)
plt1 <- PlotSplines_Paper(data1, show_DGP = TRUE, legend = TRUE)
plt1[["layers"]][[1]][["aes_params"]]$size = 1

data2 <- GenerateData(n = 500, min = 0, max = 25)
plt2 <- PlotSplines_Paper(data2, show_DGP = TRUE, legend = TRUE)
plt2[["layers"]][[1]][["aes_params"]]$size = 1

data3 <- GenerateData(n = 500, min = 0, max = 25)
plt3 <- PlotSplines_Paper(data3, show_DGP = TRUE, legend = TRUE)
plt3[["layers"]][[1]][["aes_params"]]$size = 1

data4 <- GenerateData(n = 500, min = 0, max = 25)
plt4 <- PlotSplines_Paper(data4, show_DGP = TRUE, legend = TRUE)
plt4[["layers"]][[1]][["aes_params"]]$size = 1

plot_grid <- ggarrange(plt1, plt2, plt3, plt4, 
                       common.legend = TRUE, legend = "bottom",
                       ncol = 2, nrow = 2)
plot_grid

ggsave("./Paper/Graphics/5_Implementation/GenerateData.png", width = 7, height = 4.8, unit = "in", bg = "white")
