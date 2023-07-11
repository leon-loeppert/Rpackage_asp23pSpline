# Example our function
a <- 0 # left border; recommended to set min(z)
b <- 20 # right border; recommended to set max(z)
m <- 20 # number of knots 
l <- 3 # degree of the Basis Functions
z <- seq(a, b, 0.01) # Data-vector (x-Axis): Can be replaced with actual data later

Z <- CreateBasis(z, a, b, m, l)

PlotBasisCurves(z, Z)

# Graphical compariosn with JOPS package (bbase-funktion)
library(JOPS)
JOPS_Z <- bbase(z, a, b, nseg=m-1, bdeg=l)
PlotBasisCurves(z, JOPS_Z)

# Logical comparison

attributes(JOPS_Z) <- NULL
JOPS_Z <- round(matrix(JOPS_Z, nrow=length(z)), 2)

all.equal(Z, JOPS_Z, tolerance = 0.01) # TRUE; Jippie!

