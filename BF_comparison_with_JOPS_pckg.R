# Example 
plot_curves(z, B0, tit="Basis Functions Degree = 0")
plot_curves(z, B1, tit="Basis Functions Degree = 1")
plot_curves(z, B2, tit="Basis Functions Degree = 2")
plot_curves(z, B3, tit="Basis Functions Degree = 3")
plot_curves(z, B4, tit="Basis Functions Degree = 4")


# Vergleich mit JOPS package (bbase-funktion)
library(JOPS)
plot_curves(z, bbase(z, 0, 4, nseg=m-1, bdeg=0), tit = "Basis Functions Degree = 0")
plot_curves(z, bbase(z, 0, 4, nseg=m-1, bdeg=1), tit = "Basis Functions Degree = 1")
plot_curves(z, bbase(z, 0, 4, nseg=m-1, bdeg=2), tit = "Basis Functions Degree = 2")
plot_curves(z, bbase(z, 0, 4, nseg=m-1, bdeg=3), tit = "Basis Functions Degree = 3")
plot_curves(z, bbase(z, 0, 4, nseg=m-1, bdeg=4), tit = "Basis Functions Degree = 4")



# Logical comparison
basismatrix0 <- bbase(z, 0, 4, nseg=m-1, bdeg=0)
basismatrix1 <- bbase(z, 0, 4, nseg=m-1, bdeg=1)
basismatrix2 <- bbase(z, 0, 4, nseg=m-1, bdeg=2)
basismatrix3 <- bbase(z, 0, 4, nseg=m-1, bdeg=3)
basismatrix4 <- bbase(z, 0, 4, nseg=m-1, bdeg=4)



attributes(basismatrix0) <- NULL
attributes(basismatrix1) <- NULL
attributes(basismatrix2) <- NULL
attributes(basismatrix3) <- NULL
attributes(basismatrix4) <- NULL



basismatrix0 <- round(matrix(basismatrix0, nrow=length(z)), 2)
basismatrix1 <- round(matrix(basismatrix1, nrow=length(z)), 2)
basismatrix2 <- round(matrix(basismatrix2, nrow=length(z)), 2)
basismatrix3 <- round(matrix(basismatrix3, nrow=length(z)), 2)
basismatrix4 <- round(matrix(basismatrix4, nrow=length(z)), 2)


all.equal(B0, basismatrix0, tolerance = 0.03) # Naja, fehler liegt glaub ich am JOPS code, wenn man sich deren Matrix anschaut. Nullerzeile??...
all.equal(B1, basismatrix1, tolerance = 0.03) # TRUE
all.equal(B2, basismatrix2, tolerance = 0.03) # TRUE
all.equal(B3, basismatrix3, tolerance = 0.03) # TRUE
all.equal(B4, basismatrix4, tolerance = 0.03) # TRUE
