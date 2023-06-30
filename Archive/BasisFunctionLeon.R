library(ggplot2)

# Recursive formula for creating basis functions for splines
createSplineBasis <- function(x, knots, degree) {
  n <- length(x)
  nknots <- length(knots)
  nbasis <- nknots + degree - 1
  
  basis <- matrix(NA, n, nbasis)
  
  # Calculate basis functions
  for (i in 1:nbasis) {
    basis[, i] <- ifelse(x >= knots[i] & x < knots[i + 1], 1, 0)
  }
  
  if (degree > 1) {
    for (j in 2:degree) {
      for (i in 1:(nbasis - j + 1)) {
        alpha <- (x - knots[i]) / (knots[i + j - 1] - knots[i])
        beta <- (knots[i + j] - x) / (knots[i + j] - knots[i + 1])
        basis[, i] <- alpha * basis[, i] + beta * basis[, i + 1]
      }
    }
  }
  
  return(basis)
}

# Example usage
x <- seq(0, 10, length.out = 100)  # Specify the range of x values
knots <- c(2, 4, 6)               # Specify the knots
degree <- 4                       # Specify the degree of the basis functions

basis <- createSplineBasis(x, knots, degree)

# Plot individual basis functions
df <- data.frame(x, basis)
names(df)[-1] <- paste0("Basis", 1:(dim(basis)[2]))

ggplot() +
  geom_line(data = df, aes(x = x, y = value, color = Basis)) +
  labs(x = "x", y = "Basis Function Value") +
  scale_color_brewer(palette = "Set1") +
  theme_minimal()

