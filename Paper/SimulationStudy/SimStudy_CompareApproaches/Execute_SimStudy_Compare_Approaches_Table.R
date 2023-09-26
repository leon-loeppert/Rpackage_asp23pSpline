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
source("./Paper/SimulationStudy/SimStudy_SourceCode_Compare_Model_Approaches_Table.R")

# Study parameters 
n_vec <- c(50, 150, 300, 500, 1000, 2000)
simulation_runs <- 50
functions <- c(3, 4, 5, 7, 9)

study_lin <- TRUE
study_poly2 <- TRUE
study_poly4 <- TRUE
study_poly6 <- TRUE
study_poly12 <- TRUE

# Run simulation study with parallelization ----
n_cores <- detectCores()
cl <- makeCluster(n_cores-1)
registerDoParallel(cl)

RunSimulationStudy_Compare_Approaches(n_vec,
                                      simulation_runs,
                                      functions,
                                      study_lin,
                                      study_poly2,
                                      study_poly4,
                                      study_poly6,
                                      study_poly12)
beep(3)
Sys.sleep(3)
beep(4)

env <- foreach:::.foreachGlobals
rm(list=ls(name=env), pos=env)
stopCluster(cl)