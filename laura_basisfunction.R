#
# You can learn more about package authoring with RStudio at:
#
#   http://r-pkgs.had.co.nz/
#
# Some useful keyboard shortcuts for package authoring:
#
#   Install Package:           'Ctrl + Shift + B'
#   Check Package:             'Ctrl + Shift + E'
#   Test Package:              'Ctrl + Shift + T'

#----------------------
#packages

library(ggplot2)
library(gridExtra)
library(colorspace)
install.packages("JOPS")
library(JOPS)
library(tidyverse)

#----------------------

indicatorfunction <- function(kappas,j,z) {
  if(kappas[j] <= z & z < kappas[j+1]) {
    return(1)
  } else{
    return(0)
  }
}


baseline_funktion <- function(z, kappas, order, j) {
  if(order == 0) {
    indicatorfunction(kappas,j,z)
  }  else {
    part1 <- (z - kappas[j - order])/(kappas[j]-kappas[j-order]) * baseline_funktion(z,kappas,order-1,j-1)
    part2 <- (kappas[j+1] - z)/(kappas[j+1]-kappas[j+1-order]) * baseline_funktion(z,kappas,order-1,j)
    res <- part1+part2
    return(res)
  }
}

#d is die anzahl der Basisfunktionen
#d = m + l - 1 (l ist die Ordnung)
#m Anzahl de Knoten


z <- 1
order <- 0
# m ist hier 3 + 2*l = 3 + 2*2 = 7

baseline_funktion(z,interval,order, 1)

#############################

interval <- c(0,11,22,33,44)

min <- interval[1]
max <- interval[length(interval)]
schritte <- 500
sequenz <- seq(from = min,to = max,length.out = schritte)

bmatrix <- bbase(sequenz, min, max, length(interval)-1,1)

#matplot(sequenz,bmatrix,type = 'l',lty = 1, lwd = 2, xlab = 'x',ylab = '')

Bf1 = data.frame(x = rep(sequenz, ncol(bmatrix)), y = as.vector(bmatrix),
                 id = as.factor(rep(1:ncol(bmatrix), each = schritte)))
Bf1$y[abs(Bf1$y) < 0.0001] = NA
Bf1 = na.omit(Bf1)

plt1 <- ggplot(Bf1,aes(x = x, y = y, group = id, colour = id)) +
  geom_line(size = 1.2) +
  ggtitle("Basisfunctions B-splines") +
  geom_hline(yintercept = 0, size = 0.3) +
  geom_vline(xintercept = interval, lty = 2) +
  xlab("") + ylab("") +
  JOPS_theme() +
  theme(legend.position = "none")
plt1


random <- data.frame( a = sequenz, b = c(rnorm(100, mean = 1, sd = 0.1)))
                      
random <- data.frame( a = sequenz, b = c(rnorm(25, mean = 0.5, sd = 0.1),
                                         rnorm(25, mean = 1.5, sd = 0.1),
                                         rnorm(25, mean = -0.5, sd = 0.1),
                                         rnorm(25, mean = 0, sd = 0.1)))
#plot(random)

#data und bsplines
ggplot(data = random, aes(x = a, y = b)) +
  geom_point() +
  geom_line(Bf1,mapping = aes(x = x, y = y, group = id, colour = id),size = 1.2) +
  ggtitle("Basisfunctions B-splines") +
  geom_hline(yintercept = 0, size = 0.3) +
  geom_vline(xintercept = interval, lty = 2) +
  xlab("") + ylab("") +
  JOPS_theme() +
  theme(legend.position = "none")


#----------------------
#data im interval?

erster_abschnitt <- random %>% 
  filter(a >= interval[1] ) %>%
  filter(a < interval[2])

B_erster_abschnitt <- Bf1 %>% 
  filter(id == 1) 

interval[1]
interval[2]

erster_abschnitt
B_erster_abschnitt

ggplot(data = erster_abschnitt, aes(x = a, y = b)) +
  geom_point() +
  geom_line(B_erster_abschnitt,mapping = aes(x = x, y = y, group = id, colour = id),size = 1.2) +
  ggtitle("Basisfunctions B-splines") +
  geom_hline(yintercept = 0, size = 0.3) +
  geom_vline(xintercept = interval, lty = 2) +
  xlab("") + ylab("") +
  JOPS_theme() +
  theme(legend.position = "none")

erster_abschnitt$a == B_erster_abschnitt$x

#############################

function(data, Bmatrix) {
  
}




#############################
#############################

#alternative ideas:

#############################

knots <- c(0,11,22)

degree <- 2 
d <- length(knots)
j <- 1
res_list <- list()

knots[1]+knots[length(knots)]/(length(knots)-1)
2*degree
append(knots,)

bspline_implementation <- function(z, degree, d, j){
  
  if(degree == 0) {
    res_list[degree][j] <- ifelse(z >= knots[j] & z < knots[j+1],1,0)
  }
  else {
  
  if(j <= d) {
    
    part1 <- baseline_funktion(z,degree-1,d,j-1) * (z - knots[j - degree])/(knots[j]-knots[j-degree]) 
    part2 <- baseline_funktion(z,degree-1,d,j) * (knots[j+1] - z)/(knots[j+1]-knots[j+1-degree])
    res <- part1+part2
    res_list[degree][j] <- res
    
  }
  
  return(res_list())
  }
}

bspline_implementation(3,degree,d,j)

#############################

bspline_implementation <- function(z, degree, d, j){
  
  if(degree == 0) {
  #d = m + degree - 1
    res_list[degree][j] <- ifelse(z >= knots[j] & z < knots[j+1],1,0)
  }
  else {
    
   #----------------------
   #degree 2
    
    
    
    return(res_list())
  }
}

#############################
#############################





ndx = 4
deg1 = 1 # Degree Bild 1
deg2 = 2 # Degree Bild 2
ng = 500
xmin = 0
xmax = 4
xg = seq(xmin, xmax, length = ng)
nb1 = ncol(Bg1)
Bg1 = bbase(xg, xmin, xmax, nseg = ndx, bdeg = deg1)
Bf1 = data.frame(x = rep(xg, nb1), y = as.vector(Bg1),
                 id = as.factor(rep(1:nb1, each = ng)))
Bf1$y[abs(Bf1$y) < 0.0001] = NA
Bf1 = na.omit(Bf1)

plt1 = ggplot(Bf1,aes(x = x, y = y, group = id, colour = id)) +
  geom_line(size = 1.2) +
  ggtitle("Linear B-splines") +
  geom_hline(yintercept = 0, size = 0.3) +
  xlab("") + ylab("") +
  JOPS_theme() +
  theme(legend.position = "none") +
  scale_color_manual(values = rainbow_hcl(nb1 + 1, start = 10, end = 350))

plt1
