# Clean environment
rm(list = ls())
env <- foreach:::.foreachGlobals
rm(list=ls(name=env), pos=env)
try(stopCluster(cl), silent = T)
gc()

# Load package and source Simulation Study Code
library(asp23pSpline)
library(doParallel)
library(doRNG)
library(beepr)
source("./Paper/SimulationStudy/SimStudy_BvsP_Simulation_Study_SourceCode.R")

# Study parameters 
n_vec <- c(50, 150, 300, 500, 1000, 2000)
simulation_runs <- 50
n_functions <- 10

study_B <- TRUE
study_P <- TRUE

# Spline parameters 
m <- 30
l <- 3 
d <- m + l - 1

# Run simulation study with parallelization ----
n_cores <- detectCores()
cl <- makeCluster(n_cores-1)
registerDoParallel(cl)

RunSimulationStudy(m, l, d, n_vec, simulation_runs, n_functions, study_B, study_P)
beep(3)
Sys.sleep(3)
beep(4)

env <- foreach:::.foreachGlobals
rm(list=ls(name=env), pos=env)
stopCluster(cl)

