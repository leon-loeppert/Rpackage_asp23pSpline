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
source("./Paper/SimulationStudy/SimStudy_CompareApproaches/SimStudy_SourceCode_Compare_Model_Approaches_Plot.R")

# Study parameters 
n <- 300
simulation_runs <- 50
functions <- c(5) # Funktion 5 von 10 => entspricht bei bei unserer Auswahl der dritten.

# Run simulation study with parallelization ----
n_cores <- detectCores()
cl <- makeCluster(n_cores)
registerDoParallel(cl)

RunSimulationStudy_Compare_Approaches(n = n,
                                      simulation_runs,
                                      functions)
beep(3)
Sys.sleep(3)
beep(4)

env <- foreach:::.foreachGlobals
rm(list=ls(name=env), pos=env)
stopCluster(cl)