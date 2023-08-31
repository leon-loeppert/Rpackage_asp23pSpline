

#Try out ----
#p_estimation_new <- 
#  EstimatePSpline(
#    Z, y,
#    init_method = "lmls", 
#    outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-5, 
#    maxit_outer = 20, maxit_inner_mu = 20, maxit_inner_sigma = 100,
#    lambda_criterion = "GAIC",
#    max_lambda_mu = 100, max_lambda_sigma = 1e5, 
#    lambda_optim_step = 0.2,
#    trace = TRUE
#  )
#
#microbenchmark(
#  EstimatePSpline(
#    Z, y,
#    init_method = "lmls", 
#    outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-5, 
#    maxit_outer = 20, maxit_inner_mu = 20, maxit_inner_sigma = 100,
#    lambda_criterion = "GAIC",
#    max_lambda_mu = 100, max_lambda_sigma = 1e5, 
#    lambda_optim_step = 0.2,
#    trace = TRUE
#  ), 
#  times = 1
#)


# Finding optimal default parameters ----
#library(microbenchmark)
#microbenchmark(
#  outer_iteration(outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-5,
#                  maxit_outer = 50, maxit_inner_sigma = 10, maxit_inner_mu = 10), # 3.
#  outer_iteration(outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-12,
#                  maxit_outer = 50, maxit_inner_sigma = 10, maxit_inner_mu = 10), # 2.
#  outer_iteration(outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-5,
#                  maxit_outer = 10, maxit_inner_sigma = 80, maxit_inner_mu = 10), # 1.
#  outer_iteration(outer_tol = 1e-5, mu_tol = 1e-12, sigma_tol = 1e-12,
#                  maxit_outer = 10, maxit_inner_sigma = 80, maxit_inner_mu = 10), # 4. (mit abstand)
#  times = 1
#)

#microbenchmark(outer_iteration(init_method = "lmls", 
#                               outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-5, 
#                               maxit_outer = 20, maxit_inner_mu = 20, maxit_inner_sigma = 100),
#               outer_iteration(init_method = "ols", 
#                               outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-5, 
#                               maxit_outer = 20, maxit_inner_mu = 20, maxit_inner_sigma = 100),
#               outer_iteration(init_method = "sample_statistics", 
#                               outer_tol = 1e-5, mu_tol = 1e-5, sigma_tol = 1e-5, 
#                               maxit_outer = 20, maxit_inner_mu = 20, maxit_inner_sigma = 100),
#               times = 2
#               )





# @aktiviere und deaktiviere trace


# Compare results with GAMLSS package: ----
#mu <- P_estimation$fitted$location
#sigma <- P_estimation$fitted$scale
#
#library(gamlss)
#
#gamlss_model <- gamlss(formula = y ~ pb(z) -1, sigma.formula = y ~ pb(z) - 1)
#
#gamlss_mu <- fv(gamlss_model, "mu")
#gamlss_sigma <- fv(gamlss_model, "sigma")
#plot(z, y, col = "lightgrey")
#lines(z, gamlss_mu, type = "line", col = "green")
#lines(z, gamlss_mu + 1.96*gamlss_sigma, col = "green", lty = "dotted")
#lines(z, gamlss_mu - 1.96*gamlss_sigma, col = "green", lty = "dotted")
#
#lines(z, mu, col = "red")
#lines(z, mu + 1.96*sigma, lty = "dotted", col = "red")
#lines(z, mu - 1.96*sigma, lty = "dotted", col = "red")
#
#gamlss_model$G.deviance




# Also compare sigma with real function: ----
#mysigmadf <- GenerateData(x = z, param_list = attributes(data)$DGP_parameters, dgp_sd_only = TRUE)
#
#
#
#plot(z, P_estimation$fitted$scale)
#lines(mysigmadf$x, mysigmadf$y, col = "green" )

