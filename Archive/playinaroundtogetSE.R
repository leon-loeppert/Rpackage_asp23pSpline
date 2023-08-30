resi_df <- gamlss_model$df.residual # vllt hier einfach anzal basis weil smoother nicht beachtet?
gamlss_Z <- attributes(pb(z))$X
residual <- residuals(gamlss_model)
W <- diag(1/gamlss_model$sigma.fv)


sigma_sq_hat <- 1/resi_df * (t(residual) %*% W %*% residual)


covb <- as.numeric(sigma_sq_hat) * solve(t(gamlss_Z) %*% W %*% gamlss_Z)

sqrt(diag(covb))

mu <- B_model$fitted.values$location
sigma <- B_model$fitted.values$scale

regdata <- data.frame(y = y, Z = Z)
scale_formula <- as.formula(paste("~", paste(colnames(regdata)[-1], collapse = "+"), "-1"))

B_model <- lmls(location = y ~ . -1, scale = scale_formula, data = regdata)
loc_coefs <- B_model$coefficients$location
loc_coefs
residual <- residuals(B_model)
W <- diag(1/B_model$fitted.values$scale)
resi_df <- B_model$df.residual
sigma_sq_hat <- 1/(resi_df) * (t(residual) %*% W %*% residual)

covb <- as.numeric(sigma_sq_hat) * solve(t(Z) %*% W %*% Z)
sqrt(diag(covb))

summary(B_model)

chol2inv(chol(crossprod(Z/fitted(B_model, "scale"))))
all(chol2inv(chol(crossprod(Z/fitted(B_model, "scale")))) == vcov(B_model)$location)

t(Z)%*%diag(1/B_model$fitted.values$scale)%*%Z == crossprod(Z/fitted(B_model, "scale"))

sqrt(diag(solve(t(Z) %*% Z) %*% t(Z) %*% W %*% Z %*% solve(t(Z) %*% Z)))

sqrt(diag(W))



sqrt(diag(B_model[["vcov"]][["location"]]))

exp(Z %*% B_model$coefficients$scale)
fitted(B_model, "scale") # ist sigma

# Basically das gleiche
solve(crossprod(Z/fitted(B_model, "scale")))
chol2inv(chol(crossprod(Z/fitted(B_model, "scale"))))

sqrt(diag(solve(t(Z)%*%diag(1/B_model$fitted.values$scale^2)%*%Z)))



# LOL: das ist vcov
 solve(t(Z) %*% W %*% Z)

 sigmas <- exp(Z %*% B_model$coefficients$scale)


 
     