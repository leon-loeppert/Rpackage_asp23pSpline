x = z
xl = 0
xr = 4 
nseg = 4 # m-1
bdeg = 1 # l 

dx <- (xr - xl)/nseg
knots <- seq(xl - bdeg * dx, xr + bdeg * dx, by = dx)
P <- outer(x, knots, tpower, bdeg) # ganz normales matrix pordukt
n <- dim(P)[2]
D <- diff(diag(n), diff = bdeg + 1)/(gamma(bdeg + 1) * dx^bdeg)
B <- (-1)^(bdeg + 1) * P %*% t(D)
nb <- ncol(B)
sk <- knots[(1:nb) + bdeg + 1]
Mask <- outer(x, sk, "<")
B <- B * Mask
att1 = attributes(B)
att2 = list(x = x, xl = xl, xr = xr, nseg = nseg, bdeg = bdeg, 
            type = "bbase")
attributes(B) <- append(att1, att2)
return(B)

