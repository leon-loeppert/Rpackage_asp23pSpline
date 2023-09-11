# Load package and source Simulation Study Code
library(asp23pSpline)
source("./Paper/SimulationStudy/Simulation_Study_SourceCode2.R")

# Initialize simulation study ----

# Set seed for reproducibility
set.seed(123)

# Study parameters 
n_vec <- c(100, 250, 500, 800, 1200, 2000) # Proposal: c(50, 100, 200, 300, 500, 800)
simulation_runs <- 30 # Proposal: 30
n_functions <- 1  # Proposal: 10

study_B <- TRUE
study_P <- TRUE

# Spline parameters 
m <- 30
l <- 3 
d <- m + l - 1

# Run simulation study ----
RunSimulationStudy(m, l, d, n_vec, simulation_runs, n_functions, study_B, study_P)


# Save files for further analysis ----
output_files <- grep("^metrics_func", ls(), value = TRUE)
dirname <- paste0("./Paper/SimulationStudy/MetricsData/result_", format(Sys.time(), "%F_%H%M"), "/")
dir.create(dirname)
for(output_file in output_files) {
  data <- get(output_file)
  rds_filename <- paste0(dirname, output_file, ".rds")
  saveRDS(data, file = rds_filename)
  
  message("Saved ", output_file, " to ", rds_filename, "\n")
}
