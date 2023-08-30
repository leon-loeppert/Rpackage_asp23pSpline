# Vcov location:
W <- diag(1/B_model$fitted.values$scale^2)

vcov_location <-
  solve(t(Z) %*% W %*% Z)

View(vcov_location)
View(solve(crossprod(Z/fitted(B_model, "scale"))))
View(chol2inv(chol(crossprod(Z/fitted(B_model, "scale")))))


# Vcov Scale:
vcov_scale <- solve(2 * crossprod(Z))
View(vcov_scale)
View(B_model$vcov$scale)


