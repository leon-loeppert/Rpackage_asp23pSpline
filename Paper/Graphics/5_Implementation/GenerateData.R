# Implementation: GenerateData()
library(asp23pSpline)
source("./Paper/Graphics/PlotSplines_Paper.R")

set.seed(860)

data <- GenerateData(n = 500, min = 0, max = 25)

plt <- PlotSplines_Paper(data, show_DGP = TRUE, legend = TRUE)

ggsave("./Paper/Graphics/5_Implementation/GenerateData.png", width = 5, height = 3.5, unit = "in", bg = "white")
