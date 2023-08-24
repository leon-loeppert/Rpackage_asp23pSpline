RS <- function(n.cyc = control$n.cyc, no.warn = TRUE) {
  glim.fit <- function(f, X, y, w, fv, os, step = 1, control = glim.control(), 
                       auto, gd.tol) {
    cc <- control$cc
    cyc <- control$cyc
    trace <- control$glm.trace
    bf.cyc <- control$bf.cyc
    bf.tol <- control$bf.tol
    bf.trace <- control$bf.trace
    itn <- 0
    lp <- eta <- f$linkfun(fv)
    dr <- f$dr(eta)
    dr <- 1/dr
    di <- f$G.di(fv)
    dv <- sum(w * di)
    olddv <- dv + 1
    dldp <- f$dldp(fv)
    d2ldp2 <- f$d2ldp2(fv)
    d2ldp2 <- ifelse(d2ldp2 < -1e-15, d2ldp2, -1e-15)
    wt <- -(d2ldp2/(dr * dr))
    wt <- ifelse(wt > 1e+10, 1e+10, wt)
    wt <- ifelse(wt < 1e-10, 1e-10, wt)
    wv <- (eta - os) + dldp/(dr * wt)
    if (family$type == "Mixed") 
      wv <- ifelse(is.nan(wv), 0, wv)
    iterw <- FALSE
    who <- f$who
    smooth.frame <- f$smooth.frame
    s <- f$smooth
    while (abs(olddv - dv) > cc && itn < cyc) {
      itn <- itn + 1
      lpold <- lp
      sold <- s
      if (any(is.na(wt)) || any(is.na(wv))) 
        stop("NA's in the working vector or weights for parameter ", 
             names(formals(f$valid)), "\n")
      if (any(!is.finite(wt)) || any(!is.finite(wv))) 
        stop("Inf values in the working vector or weights for parameter ", 
             names(formals(f$valid)), "\n")
      if (length(who) > 0) {
        fit <- additive.fit(x = X, y = wv, w = wt * 
                              w, s = s, who = who, smooth.frame, maxit = bf.cyc, 
                            tol = bf.tol, trace = bf.trace)
        lp <- if (itn == 1) 
          fit$fitted.values
        else step * fit$fitted.values + (1 - step) * 
          lpold
        s <- if (itn == 1) 
          fit$smooth
        else step * fit$smooth + (1 - step) * sold
      }
      else {
        fit <- lm.wfit(X, wv, wt * w, method = "qr")
        lp <- if (itn == 1) 
          fit$fitted.values
        else step * fit$fitted.values + (1 - step) * 
          lpold
      }
      eta <- lp + os
      fv <- f$linkinv(eta)
      di <- f$G.di(fv)
      olddv <- dv
      dv <- sum(w * di)
      if (dv > olddv && itn >= 2 && auto == TRUE) {
        for (i in 1:5) {
          lp <- (lp + lpold)/2
          eta <- lp + os
          fv <- f$linkinv(eta)
          di <- f$G.di(fv)
          dv <- sum(w * di)
          if (length(who) > 0) 
            s <- (s + sold)/2
          if ((olddv - dv) > cc) 
            break
        }
      }
      if ((dv > olddv + gd.tol) && itn >= 2 && iterw == 
          FALSE) {
        warning("The deviance has increased in an inner iteration for ", 
                names(formals(f$valid)), "\n", "Increase gd.tol and if persist, try different steps", 
                "\n", "or model maybe inappropriate")
        iterw <- TRUE
      }
      if (is.na(!f$valid(fv))) 
        stop("fitted values in the inner iteration out of range")
      dr <- f$dr(eta)
      dr <- 1/dr
      dldp <- f$dldp(fv)
      d2ldp2 <- f$d2ldp2(fv)
      d2ldp2 <- ifelse(d2ldp2 < -1e-15, d2ldp2, -1e-15)
      wt <- -(d2ldp2/(dr * dr))
      wt <- ifelse(wt > 1e+10, 1e+10, wt)
      wt <- ifelse(wt < 1e-10, 1e-10, wt)
      wv <- (eta - os) + dldp/(dr * wt)
      if (family$type == "Mixed") 
        wv <- ifelse(is.nan(wv), 0, wv)
      if (trace) 
        cat("GLIM iteration ", itn, " for ", names(formals(f$valid)), 
            ": Global Deviance = ", format(round(dv, 
                                                 4)), " \n", sep = "")
    }
    pen <- 0
    if (length(who) > 0) {
      pen <- sum(eta * wt * (wv - eta))
    }
    c(fit, list(fv = fv, wv = wv, wt = wt, eta = eta, 
                os = os, pen = pen))
  }
  c.crit <- control$c.crit
  trace <- control$trace
  autostep <- control$autostep
  mu.step <- control$mu.step
  sigma.step <- control$sigma.step
  nu.step <- control$nu.step
  tau.step <- control$tau.step
  gd.tol <- control$gd.tol
  iter <- control$iter
  conv <- FALSE
  G.dev.incr <- eval(G.dev.expr)
  G.dev <- sum(w * G.dev.incr)
  G.dev.old <- G.dev + 1
  while (abs(G.dev.old - G.dev) > c.crit && iter < n.cyc) {
    if ("mu" %in% names(family$parameters)) {
      if (family$parameter$mu == TRUE & mu.fix == 
          FALSE) {
        mu.fit <<- glim.fit(f = mu.object, X = mu.X, 
                            y = y, w = w, fv = mu, os = mu.offset, step = mu.step, 
                            control = i.control, gd.tol = gd.tol, auto = autostep)
        mu <<- mu.fit$fv
        mu.object$smooth <- mu.fit$smooth
      }
    }
    if ("sigma" %in% names(family$parameters)) {
      if (family$parameter$sigma == TRUE & sigma.fix == 
          FALSE) {
        sigma.fit <<- glim.fit(f = sigma.object, X = sigma.X, 
                               y = y, w = w, fv = sigma, os = sigma.offset, 
                               step = sigma.step, control = i.control, 
                               gd.tol = gd.tol, auto = autostep)
        sigma <<- sigma.fit$fv
        sigma.object$smooth <- sigma.fit$smooth
      }
    }
    if ("nu" %in% names(family$parameters)) {
      if (family$parameter$nu == TRUE & nu.fix == 
          FALSE) {
        nu.fit <<- glim.fit(f = nu.object, X = nu.X, 
                            y = y, w = w, fv = nu, os = nu.offset, step = nu.step, 
                            control = i.control, gd.tol = gd.tol, auto = autostep)
        nu <<- nu.fit$fv
        nu.object$smooth <- nu.fit$smooth
      }
    }
    if ("tau" %in% names(family$parameters)) {
      if (family$parameter$tau == TRUE & tau.fix == 
          FALSE) {
        tau.fit <<- glim.fit(f = tau.object, X = tau.X, 
                             y = y, w = w, fv = tau, os = tau.offset, 
                             step = tau.step, control = i.control, gd.tol = gd.tol, 
                             auto = autostep)
        tau <<- tau.fit$fv
        tau.object$smooth <- tau.fit$smooth
      }
    }
    G.dev.old <- G.dev
    G.dev.incr <- eval(G.dev.expr)
    G.dev <- sum(w * G.dev.incr)
    iter <- iter + 1
    fiter <<- iter
    if (trace) 
      cat("GAMLSS-RS iteration ", iter, ": Global Deviance = ", 
          format(round(G.dev, 4)), " \n", sep = "")
    if (G.dev > (G.dev.old + gd.tol) && iter > 1) 
      stop(paste("The global deviance is increasing", 
                 "\n", "Try different steps for the parameters or the model maybe inappropriate"))
  }
  if (abs(G.dev.old - G.dev) < c.crit) 
    conv <- TRUE
  else FALSE
  if (!conv && no.warn) 
    warning("Algorithm RS has not yet converged")
  conv
}