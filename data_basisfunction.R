###############################
#Basisfunction and Data
###############################

#install packages if necessary

#load packages
library(tidyverse)

###############################DATA-HANDLING######

#data
a <- 0
b <- 4
m <- 5
l <- 1
z <- seq(a, b, 0.05)
d <- m + l - 1

h = (b-a)/(m-1)

knots <- c()
for(j in 1:m){
  knots[j] <- a + (j-1)*h 
}
knots

interval <- knots

#############################
min <- interval[1]
max <- interval[length(interval)]
schritte <- 400
sequenz <- seq(from = min,to = max,length.out = schritte)

bmatrix <- bbase(sequenz, min, max, length(interval)-1,1)

#matplot(sequenz,bmatrix,type = 'l',lty = 1, lwd = 2, xlab = 'x',ylab = '')

Bf1 = data.frame(x = rep(sequenz, ncol(bmatrix)), y = as.vector(bmatrix),
                 id = as.factor(rep(1:ncol(bmatrix), each = schritte)))
Bf1$y[abs(Bf1$y) < 0.0001] = NA
Bf1 = na.omit(Bf1)

#random <- data.frame( a = sequenz, b = c(rnorm(100, mean = 1, sd = 0.1)))

length_random <- schritte/(length(interval)-1)/(length(interval)-1)

random <- data.frame( a = sequenz, b = c(rnorm(length_random, mean = 0.5, sd = 0.1),
                                         rnorm(length_random, mean = 1.5, sd = 0.1),
                                         rnorm(length_random, mean = -0.5, sd = 0.1),
                                         rnorm(length_random, mean = 0, sd = 0.1)))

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

###############################FUNCTION#####

plot_firstspline_overall <- function(data, Bmatrix, interval) {
  
  plt_list <- list()
  #for (i in 1:(length(interval)-1)) {
  data_interval_part <- data #%>% 
    #filter(a >= interval[i] ) %>%
    #filter(a < interval[i+1])
  
  B_interval_part <- Bmatrix #%>% 
    #filter(id == 1) 
  
  Matrix_entry <- data.frame(x = data_interval_part$a,
                             y = data_interval_part$b)
  
  plt <- ggplot(data = data_interval_part, aes(x = a, y = b)) +
    geom_point() +
    geom_line(B_interval_part,mapping = aes(x = x, y = y, group = id, colour = id),size = 1.2) +
    ggtitle("Basisfunctions B-splines") +
    geom_hline(yintercept = 0, size = 0.3) +
    geom_vline(xintercept = interval, lty = 2) +
    xlab("") + ylab("") +
    JOPS_theme() +
    theme(legend.position = "none") +
    geom_line(Matrix_entry, mapping = aes(x,y,colour = "blue"), size = 1.2)
  #}
  return(plt)
}

#----------------------

plot_firstspline(random, Bf1,interval)



#############################FUNCTION BASED ON Deg0123.R######


#z-values at those points we want to evaluate
z

#data: x and y values in the datamatrix
#here for example cos(x) used
data_z <- data.frame(x = z, y = cos(z))
plot(data_z)

#degree = 1
#Datamatrix
B1 <- b1(d, z, knots)
Z <- B1

#calculate the weights
gewichte <- solve(t(Z)%*%Z)%*%t(Z)%*%data_z$y

#weighted Z values
z
weighted_Z <- matrix(nrow = nrow(Z), ncol = ncol(Z))
for (i in 1:length(gewichte)) {
  weighted_Z[,i] <- Z[,i]*gewichte[i]
}

#calculate the function
f <- apply(weighted_Z, 1, sum)

#plot
plot_spline <- data.frame(x = z, y = f)
ggplot(data = plot_spline, aes(x = z, y = f)) +
  geom_line(colour = "red", size = 1.2) +
  geom_point(data = data_z, aes(x = x, y = y)) +
  labs(title="approximated Spline (red) fpr the real data (black)",
       x="z", y = "y")
  
  
#############################
#############################
