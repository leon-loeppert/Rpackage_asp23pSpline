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
source("./Paper/SimulationStudy/Simulation_Study_SourceCode.R")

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

## Save files for further analysis ----
#output_files <- grep("^metrics_func", ls(), value = TRUE)
#time <- format(Sys.time(), "%F_%H%M")
#dirname <- paste0("./Paper/SimulationStudy/MetricsData/result_", time, "/")
#dir.create(dirname)
#for(output_file in output_files) {
#  data <- get(output_file)
#  rds_filename <- paste0(dirname, output_file, ".rds")
#  saveRDS(data, file = rds_filename)
#  
#  message("Saved ", output_file, " to ", rds_filename, "\n")
#}
## Save info txt
#file_name <- paste0("simulation_info_", time, ".txt")
#content <- paste(
#  "##############################\n",
#  "Simulation run:", format(Sys.time(), "%F_%H%M"), "\n",
#  "##############################\n",
#  "\n",
#  "n vector: ", deparse(n_vec), "\n",
#  "simulation runs: ", simulation_runs, "\n",
#  "number of functions: ", n_functions, "\n",
#  "Study B: ", ifelse(study_B, "yes", "no"), "\n",
#  "Study P: ", ifelse(study_P, "yes", "no"), "\n",
#  sep = ""
#)
#file_path <- file.path(dirname, file_name)
#cat(content, file = file_path)
#message("Saved info file to:", file_path, "\n")
