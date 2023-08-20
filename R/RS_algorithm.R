Y <- matrix(mtcars$mpg, ncol = 1)
X <- cbind(1, mtcars$disp)
N <- nrow(X)

rX <- qr(X)$rank                       

sigma_sq_hat <-
  1/(N-rX) * t(Y) %*% (diag(N) - X %*% solve(crossprod(X))%*%t(X))%*%Y

sigma_hat <- sqrt(sigma_sq_hat)

W <- diag(N)*1/as.numeric(sigma_sq_hat)

beta <- solve(crossprod(X))%*%t(X)%*%Y

fitted(model)

log(abs(Y - X %*% beta))

