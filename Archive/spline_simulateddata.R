#############################
#Fit the spline to simulated data

source("C:/Users/Laura Böhme/Documents/STUDIUM/Master/Semester2/ASP/asp-splines/Deg0123.R") 

#############################

#----------------------
#simulated data function-----

simulate_data <- function() {

set.seed(344)
x1 <- sample(seq(0, 4.9, 0.01), size = 600, replace = T)
x2 <- sample(seq(5, 14.9, 0.01), size = 450, replace = T)
x3 <- sample(seq(15, 24, 0.01), size = 600, replace = T)

x <- c(x1,x2,x3)

y <- ifelse(x < 15,
                2+10 * cos(-0.4 * x) + rnorm(length(x2), sd = 12),
                (2 * x) - 0.25 * x ^ 2 + 40 + rnorm(length(x3), sd = 22)
         )

y<-scale(y)


df <- data.frame(x=x, y=y)
dat <- df[sample(nrow(df), size = 0.25*nrow(df), replace = F),]
dat <- data.frame(x=dat$x, y=dat$y)
dat <- dat[order(dat$x), ]

return(dat)

}

#----------------------
#pre defined values------


dat <- simulate_data()
#plot(dat)

#interval
a <- floor(min(dat$x))
b <- ceiling(max(dat$x))

#number of knots
m <- 5

#degree of splines
l <- 3

#values to evaluate at
z <- dat$x #seq(a, b, 0.05)

#number of basisfunction
d <- m + l - 1

#equidistant knots
h = (b-a)/(m-1)

#knots
knots <- c()
for(j in 1:m){
  knots[j] <- a + (j-1)*h 
}
knots

#----------------------
#spline plotting

spline <- function(l,d,z,knots,Z,dat) {

#z-values at those points we want to evaluate
#z

#dat: x and y values of the original data
#from the simulated data
#plot(dat)

#degree 
#Datamatrix
#l = 
  
if(l == 1) {
  Z <- b1(d, z, knots)
} else if(l == 2) {
  Z <- b2(d, z, knots)
} else if(l == 3) {
  Z <- b3(d, z, knots)
} else if(l == 4) {
  Z <- b4(d, z, knots)
}



#calculate the weights
gewichte <- solve(t(Z)%*%Z)%*%t(Z)%*%dat$y

#weighted Z values
#z
weighted_Z <- matrix(nrow = nrow(Z), ncol = ncol(Z))
for (i in 1:length(gewichte)) {
  weighted_Z[,i] <- Z[,i]*gewichte[i]
}

#calculate the function
f <- apply(weighted_Z, 1, sum)

title_string <- paste0("Spline of degree: ",l," for simulated data")

#plot
plot_spline <- data.frame(x = z, y = f)
plt1 <- ggplot(data = plot_spline, aes(x = z, y = f)) +
  geom_line(colour = "red", size = 1.2) +
  geom_point(data = dat, aes(x = x, y = y)) +
  labs(title=title_string,
       x="z", y = "y")

return(plt1)

}


plt1 <- spline(4,d,z,knots,dat = simulate_data())
plt1

#----------------------
#plotting the scale basis function

degree = 3
plot_curves(z,weighted_Z)

#############################

#############################

