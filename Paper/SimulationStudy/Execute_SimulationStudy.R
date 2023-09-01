library(asp23pSpline)
source("./Paper/SimulationStudy/Simulation_Study_SourceCode.R")


# Initialize simulation study ----

# Study parameters 
n_vec <- c(50, 200, 500, 800, 1000) # Proposal: c(50, 200, 500, 800, 1000)
simulation_runs <- 20 # Proposal: 20
n_functions <- 5  # Proposal: 5
study_B <- TRUE
study_P <- TRUE

# Spline parameters 
m <- 40
l <- 3 
d <- m + l - 1

# Run simulation study ----
RunSimulationStudy(m, l, d, n_vec, simulation_runs, n_functions, study_B, study_P)

# Save files for further analysis ----
output_files <- grep("^metrics_func", ls(), value = TRUE)
for(output_file in output_files) {
  data <- get(output_file)
  rds_filename <- paste0("./Paper/SimulationStudy/MetricsData/", output_file, ".rds")
  saveRDS(data, file = rds_filename)
  
  message("Saved ", output_file, " to ", rds_filename, "\n")
}
