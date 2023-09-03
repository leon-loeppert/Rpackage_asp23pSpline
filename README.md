
<!-- README.md is generated from README.Rmd. Please edit that file -->

# asp23pSpline

## Introduction

This package is a student project by **Laura Böhme**
(<laura.boehme@stud.uni-goettingen.de>) and **Leon Löppert**
(<leon.loeppert@stud.uni-goettingen.de>) who are both master’s students
enrolled in the *M.Sc. Applied Statistics* program at the University of
Göttingen (Germany). In the course *Advanced Statistical Programming
(summer term 2023)* our task was to develop a fully functional R package
with code and package documentation as well as unit and integration
tests. All topics deal with a different statistical methodology. We
decided for the **Estimation of Non-Linear Covariate Effects With
P-Splines** which includes the implementation of basis functions /
design matrix, the smoothness penalty and an optimization algorithm. The
project was under supervision of *Quentin Seifert*
(<quentinedward.seifert@uni-goettingen.de>).

For the user, we decided to implement a function `GenerateData()`
generating random data from a complex mathematical function. This
process not only models varying location (= mean or $\mu$) but also
scale (= standard deviation or $\sigma$) across the data. The foundation
of estimating the non-linear effect of one covariate on a gaussian
response with Splines is the implementation of basis functions via
`GenerateBasis()`.

The main function of our package `EstimateSplines()` integrates these
calculations and allows the user to fit a B-Spline or P-Spline model for
the data provided. The optimization algorithm in the B-Spline fitting
implements the *Fisher-Scoring algorithm* from *Hannes Riebl’s*
(<hriebl@uni-goettingen.de>) *lmls*-package (see [Riebl, H.,
2022](https://cran.r-project.org/web/packages/lmls/vignettes/lmls.pdf)).
Our P-Spline optimization algorithm is an adapted version of the so
called *RS-algorithm* by [Stasinopoulos et
al. (2017)](https://doi.org/10.1201/b21973). Basically, this is an
*iteratively reweighted least squares algorithm*, where the $\mu$ and
$\sigma$ are alternately optimized while the other parameter is held
constant, respectively. After each of these so called *inner iterations*
an additional optimization of the penalty parameter $\lambda$ based on
the target function for *GCV* or *GAIC* is performed. The
maximum-likelihood optimization stops when the outer global deviance,
based on the log-likelihood for the normal distribution, converges. The
model outputs are of class `SplineEstimation` and not only list fitted
values for location and scale but also other desired metrics like the
weights in the linear predictor based on weighted basis matrices,
goodness of fit measures, degrees of freedom, variance-covariance
matrices, residuals and many more.

We round off our package with functions based on the `ggplot2` library
that allow plotting the results of the functions above. The function
`PlotBasisCurves()` lets the user plot original, weighted and penalized
basis matrices. With `PlotSplines()` we integrate a generic plotting
function for B- and P-Splines, the data as well as its underlying data
generating process.

To examine statistical properties of our functions we also perform a
simulation study that assesses in-sample metrics like *bias*, *MSE*, and
*emprical standard deviation* of the fitted values for $\mu$. The
setting of the simulation study includes varying data generating
functions and number of observations used for estimation.

The theory about the statistical methodology of B- and P-Splines, a
documentation of their implementation in our package, and the results of
our simulation study are recorded in the paper we provide together with
this package.

## Installation

You can install the latest version of the *asp23pSpline* package like
so:

``` r
devtools::install_git("https://gitlab.gwdg.de/team-datendrang/asp-splines", build_vignettes = TRUE, build_manual = TRUE)
```

Make sure that you have `R >= 4.1.0` installed and keep all the
dependencies up to date. After sucessfully installing the package you
can load it into your R library.

``` r
library("asp23pSpline")
#> Lade nötiges Paket: lmls
#> Lade nötiges Paket: ggplot2
```

## Guide and Code Examples

In this guide, we will give you a more detailed walk through our package
and its various functionalities with additional explanations and code
examples.

### 1. Data Generation and Visualization

#### 1.1. Data Simulation

Let’s start by simulating some data for your analysis. We generate a
dataset with 500 observations and store the explanatory variable `x`and
the response `y` as objects in the environment. Of course, you can also
take your own datasets, but note that only one covariate may be
included. However, using fewer than 50 observations is not recommended.

``` r
set.seed(247)
data <- GenerateData(
  n = 500,
  randomness = TRUE,
  min = 0,
  max = 25,
  ordered = TRUE
)

z <- data$x 
y <- data$y
```

#### 1.1.2. Data Visualization

We can visualize the generated data using the following plot function:

``` r
PlotSplines(data = data)
```

<img src="man/figures/README-VisualizeData-1.png" width="90%" height="90%" />

### 2. Basis Functions

#### 2.1. Setting Parameters

Before we proceed, we need to set some parameters for the basis
functions. We want to estimate our Splines over the full width of the
data. Further, we decide for an intial value of `m` = 40 knots. Using
such a high number for knots might lead to overfitting in the B-Spline
but this problem will be solved in the smoothing procedure of the
P-Spline optimization. Lastly, it is common practice to use basis
functions of degree 3.

- a: left border, recommended to set to min(z)
- b: right border, recommended to set to max(z)
- m: number of knots
- l: degree of the basis functions

``` r
a <- min(z)
b <- max(z)
m <- 40
l <- 3
```

#### 2.2. Creating Basis Matrix

Now, let’s create the basis matrix using the specified parameters and
equidistant knots:

``` r
Z <- CreateBasis(z, a, b, m, l, quantile_based = FALSE)

print(Z[1:10, 1:10])
#>               B1        B2        B3           B4 B5 B6 B7 B8 B9 B10
#>  [1,] 0.16666667 0.6666667 0.1666667 0.000000e+00  0  0  0  0  0   0
#>  [2,] 0.13108665 0.6609767 0.2078608 7.586933e-05  0  0  0  0  0   0
#>  [3,] 0.10375450 0.6468700 0.2488553 5.201956e-04  0  0  0  0  0   0
#>  [4,] 0.04885147 0.5728716 0.3719698 6.307092e-03  0  0  0  0  0   0
#>  [5,] 0.04474511 0.5630673 0.3847379 7.449689e-03  0  0  0  0  0   0
#>  [6,] 0.04420739 0.5617127 0.3864656 7.614279e-03  0  0  0  0  0   0
#>  [7,] 0.03354661 0.5307771 0.4238541 1.182220e-02  0  0  0  0  0   0
#>  [8,] 0.01429514 0.4415294 0.5150639 2.911155e-02  0  0  0  0  0   0
#>  [9,] 0.01049690 0.4132582 0.5398596 3.638538e-02  0  0  0  0  0   0
#> [10,] 0.01010216 0.4099198 0.5426692 3.730878e-02  0  0  0  0  0   0
```

#### 2.3. Visualizing Basis Functions

You can visualize the untransformed basis functions as follows:

``` r
PlotBasisCurves(Z, legend = FALSE)
```

<img src="man/figures/README-VisualizeBasis-1.png" width="90%" height="90%" />

### 3. B-splines

#### 3.1. Estimating B-spline

Next, we’ll estimate the B-spline with location and scale components and
get an overview over the estimation output:

``` r
B_estimation <- 
  EstimateSplines(
    z, y,                   
    knots = m, 
    degree = l,
    quantile_based = FALSE,
    spline_type = "B"
    )

summary(B_estimation)
#> ==================================================================
#> ---------------   asp23pSpline Estimation Output   ---------------
#> ==================================================================
#> 
#> Estimation type: 'B-Spline' | Family: 'Normal' | Method: 'ML'
#> 
#> == Basis:
#> Degree: 3 | Knots: 40 (equidistant) | Basis functions: 42
#> 
#> == Algorithm:
#> Type: 'lmls-Package' | Iterations: 15 
#> 
#> == Deviance residuals:
#>       Min.    1st Qu.     Median    3rd Qu.        Max 
#>  -92.72340  -16.81863   -1.54178   17.22765   90.28665 
#> 
#> == Location coefficients (identity link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1    -78.870    286.855  -0.275   0.7835     
#> B2     -4.122     61.494  -0.067   0.9466     
#> B3     50.801     38.751   1.311   0.1906     
#> B4     28.543     24.444   1.168   0.2436     
#> B5     28.923     17.352   1.667   0.0963 . 
#> B6     26.311     24.091   1.092   0.2754     
#> B7      6.615     27.138   0.244   0.8075     
#> B8     46.098     20.879   2.208   0.0278 * 
#> B9      7.116     18.911   0.376   0.7069     
#> B10    44.901     19.595   2.291   0.0224 * 
#> B11    25.966     20.497   1.267   0.2059     
#> B12    30.788     17.904   1.720   0.0862 . 
#> B13   -13.101     16.713  -0.784   0.4335     
#> B14    20.151     20.423   0.987   0.3244     
#> B15     9.207     15.323   0.601   0.5483     
#> B16   -24.770     18.931  -1.308   0.1914     
#> B17    -2.076     14.266  -0.146   0.8844     
#> B18   -17.981     16.741  -1.074   0.2834     
#> B19   -11.982     13.846  -0.865   0.3873     
#> B20     4.206     17.502   0.240   0.8102     
#> B21     4.751     17.409   0.273   0.7850     
#> B22     9.190     15.767   0.583   0.5603     
#> B23    11.763     15.699   0.749   0.4541     
#> B24    60.792     15.330   3.966   0.0001 *** 
#> B25    37.268     18.022   2.068   0.0393 * 
#> B26    49.142     13.520   3.635   0.0003 *** 
#> B27    65.777     15.761   4.173   0.0000 *** 
#> B28    53.696     14.639   3.668   0.0003 *** 
#> B29    77.911     13.298   5.859   0.0000 *** 
#> B30    40.870     13.804   2.961   0.0032 ** 
#> B31    43.695     16.365   2.670   0.0079 ** 
#> B32    42.446     10.755   3.947   0.0001 *** 
#> B33    -7.831     10.674  -0.734   0.4636     
#> B34     9.445     15.211   0.621   0.5350     
#> B35   -29.750     10.319  -2.883   0.0041 ** 
#> B36   -17.468     13.204  -1.323   0.1866     
#> B37   -65.748      9.615  -6.838   0.0000 *** 
#> B38   -55.967     10.458  -5.352   0.0000 *** 
#> B39   -48.411     13.504  -3.585   0.0004 *** 
#> B40   -60.166     16.509  -3.644   0.0003 *** 
#> B41    10.148     36.261   0.280   0.7797     
#> B42  -327.646    223.019  -1.469   0.1426     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> == Scale coefficients (log link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1      1.589      6.360   0.250   0.8028     
#> B2      3.544      1.224   2.895   0.0040 ** 
#> B3      3.711      0.726   5.113   0.0000 *** 
#> B4      3.842      0.500   7.678   0.0000 *** 
#> B5      2.948      0.420   7.019   0.0000 *** 
#> B6      3.586      0.487   7.370   0.0000 *** 
#> B7      3.883      0.478   8.123   0.0000 *** 
#> B8      3.598      0.437   8.228   0.0000 *** 
#> B9      3.017      0.442   6.827   0.0000 *** 
#> B10     3.930      0.398   9.879   0.0000 *** 
#> B11     3.396      0.463   7.339   0.0000 *** 
#> B12     3.465      0.454   7.638   0.0000 *** 
#> B13     2.656      0.463   5.738   0.0000 *** 
#> B14     4.094      0.441   9.273   0.0000 *** 
#> B15     2.811      0.375   7.487   0.0000 *** 
#> B16     4.317      0.436   9.900   0.0000 *** 
#> B17     2.058      0.483   4.264   0.0000 *** 
#> B18     3.993      0.456   8.765   0.0000 *** 
#> B19     2.458      0.436   5.635   0.0000 *** 
#> B20     3.737      0.440   8.491   0.0000 *** 
#> B21     3.111      0.476   6.536   0.0000 *** 
#> B22     3.191      0.413   7.730   0.0000 *** 
#> B23     3.854      0.403   9.551   0.0000 *** 
#> B24     2.197      0.504   4.364   0.0000 *** 
#> B25     4.139      0.451   9.187   0.0000 *** 
#> B26     2.573      0.415   6.196   0.0000 *** 
#> B27     3.432      0.467   7.343   0.0000 *** 
#> B28     3.026      0.456   6.641   0.0000 *** 
#> B29     3.161      0.418   7.561   0.0000 *** 
#> B30     2.988      0.432   6.921   0.0000 *** 
#> B31     3.598      0.493   7.302   0.0000 *** 
#> B32     2.378      0.437   5.444   0.0000 *** 
#> B33     2.543      0.449   5.658   0.0000 *** 
#> B34     4.153      0.442   9.396   0.0000 *** 
#> B35     1.825      0.446   4.092   0.0001 *** 
#> B36     3.571      0.502   7.110   0.0000 *** 
#> B37     2.200      0.450   4.887   0.0000 *** 
#> B38     3.196      0.437   7.321   0.0000 *** 
#> B39     2.581      0.591   4.365   0.0000 *** 
#> B40     2.680      0.685   3.911   0.0001 *** 
#> B41     3.602      1.235   2.916   0.0037 ** 
#> B42     2.733      6.762   0.404   0.6862     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Number of obervations      :     500 
#> Degrees of freedom for fit :   84.00 
#> Residual degrees of freedom:  416.00 
#> 
#> Log-likelihood :  -2322.55 
#> Global deviance:   4645.10 
#> AIC            :   4813.10 
#> SBC            :   4651.31 
#> ==================================================================
```

Note that for the outputs of the `EstimateSplines()` function, we
defined our own class:

``` r
class(B_estimation)
#> [1] "SplineEstimation"
```

The B-Spline optimization is performed using the Fisher-Scoring
algorithm from the `lmls`-package available on CRAN.

#### 3.2. Extracting B-spline Components

In the `SplineEstimation` output all the information about the
estimation is stored

Now lets extract the $\beta$ weights, the weighted basis matrix and the
fitted values for $\mu$, which are the most interesting components of
the B-Spline estimation:

``` r
betas <- B_estimation$weights$location
B_weighted_Z_loc <- B_estimation$weighted_basis$location
B_mu_hat <- fitted(B_estimation)$location

print(betas[1: 10])
#>       Z.B1       Z.B2       Z.B3       Z.B4       Z.B5       Z.B6       Z.B7 
#> -78.869933  -4.122024  50.801350  28.543108  28.923216  26.311417   6.615222 
#>       Z.B8       Z.B9      Z.B10 
#>  46.097730   7.116296  44.900738
print(B_weighted_Z_loc[1:10, 1:10])
#>                B1        B2        B3          B4 B5 B6 B7 B8 B9 B10
#>  [1,] -13.1449889 -2.748016  8.466892 0.000000000  0  0  0  0  0   0
#>  [2,] -10.3387954 -2.724562 10.559609 0.002165547  0  0  0  0  0   0
#>  [3,]  -8.1831105 -2.666414 12.642185 0.014847999  0  0  0  0  0   0
#>  [4,]  -3.8529123 -2.361390 18.896570 0.180023996  0  0  0  0  0   0
#>  [5,]  -3.5290440 -2.320977 19.545207 0.212637286  0  0  0  0  0   0
#>  [6,]  -3.4866341 -2.315393 19.632976 0.217335192  0  0  0  0  0   0
#>  [7,]  -2.6458187 -2.187876 21.532359 0.337442325  0  0  0  0  0   0
#>  [8,]  -1.1274568 -1.819995 26.165944 0.830934070  0  0  0  0  0   0
#>  [9,]  -0.8278900 -1.703460 27.425594 1.038551890  0  0  0  0  0   0
#> [10,]  -0.7967564 -1.689699 27.568330 1.064908655  0  0  0  0  0   0
print(B_mu_hat[1:10])
#>         1         2         3         4         5         6         7         8 
#> -7.426113 -2.501583  1.807509 12.862292 13.907823 14.048284 17.036107 24.049426 
#>         9        10 
#> 25.932796 26.146783
```

You can not only visualize normal basis functions, but also the weighted
basis functions with the functions provided in our package:

``` r
PlotBasisCurves(B_weighted_Z_loc, legend = FALSE)
```

<img src="man/figures/README-B_plot_weighted-1.png" width="90%" height="90%" />

Just in case the initial number of knots `m` was set to high and a
warning due to a numerical computation error gets printed to the
console, our algorithm automatically reduces the number of knots `m`
used for the creation of basis functions and re-runs the optimization
procedure until there it is mathematically solveable. You can get the
adjusted `Z` matrix and its number of knots `m` in the output list of
your `SplineEstimation` object.

``` r
 Z <- B_estimation$basis_matrix$Z
 m <- B_estimation$basis_matrix$knots$m
 
 dim(Z)
#> [1] 500  42
 print(m)
#> [1] 40
```

You can see that this is not the case here.

#### 3.3. Visualizing B-splines

You can visualize the B-splines with confidence intervals:

``` r
B_plot <-   
  PlotSplines(
    B_estimation = B_estimation,
    CI = TRUE, 
    level = 0.95, 
    legend = TRUE
  )
B_plot
```

<img src="man/figures/README-VisualizeB-1.png" width="90%" height="90%" />

You can see that the P-Spline clearly overfits the data. This is why we
introduce the smoothness penalty term and provide a solution to estimate
a smoother curve through the data.

### 4. P-splines

#### 4.1. Estimating P-spline

Now, let’s estimate the P-spline with location and scale components and
show an overview over the estimation results:

``` r
P_estimation <-       
  EstimateSplines(
    z, y,
    knots = m,
    degree = l,                      
    quantile_based = FALSE,           
    spline_type = "P",               
    init_method = "lmls",            
    lambda_criterion = "GAIC",       
    trace = FALSE,                    
    order_penalty_matrix = 2)

summary(P_estimation)
#> ==================================================================
#> ---------------   asp23pSpline Estimation Output   ---------------
#> ==================================================================
#> 
#> Estimation type: 'P-Spline' | Family: 'Normal' | Method: 'ML'
#> 
#> == Basis:
#> Degree: 3 | Knots: 40 (equidistant) | Basis functions: 42
#> 
#> == Algorithm:
#> Type: 'Adjusted RS-Algorithm' | Initialization: 'lmls'
#> Lambda optimization criterion: 'GAIC'
#> Algorithm converged after 3 outer iterations.
#> 
#> == Deviance residuals:
#>       Min.    1st Qu.     Median    3rd Qu.        Max 
#> -91.115136 -17.345532  -0.775892  17.046606  87.932242 
#> 
#> == Location coefficients (identity link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1     19.837    339.063   0.059   0.9534     
#> B2     22.423     64.858   0.346   0.7297     
#> B3     24.862     38.188   0.651   0.5153     
#> B4     26.441     25.912   1.020   0.3080     
#> B5     26.904     21.429   1.255   0.2099     
#> B6     26.800     24.302   1.103   0.2707     
#> B7     27.014     23.536   1.148   0.2516     
#> B8     27.730     21.054   1.317   0.1884     
#> B9     28.342     20.937   1.354   0.1765     
#> B10    27.979     18.543   1.509   0.1320     
#> B11    25.319     21.114   1.199   0.2310     
#> B12    20.220     20.378   0.992   0.3215     
#> B13    13.805     20.446   0.675   0.4999     
#> B14     7.195     19.141   0.376   0.7072     
#> B15     0.332     15.940   0.021   0.9834     
#> B16    -6.199     18.231  -0.340   0.7340     
#> B17   -10.672     19.870  -0.537   0.5915     
#> B18   -12.034     18.332  -0.656   0.5118     
#> B19    -9.902     17.306  -0.572   0.5675     
#> B20    -4.668     17.062  -0.274   0.7845     
#> B21     2.777     18.108   0.153   0.8782     
#> B22    12.074     15.457   0.781   0.4351     
#> B23    23.125     14.840   1.558   0.1198     
#> B24    34.631     18.237   1.899   0.0582 . 
#> B25    44.860     15.972   2.809   0.0052 ** 
#> B26    53.301     14.514   3.672   0.0003 *** 
#> B27    59.373     16.057   3.698   0.0002 *** 
#> B28    61.857     15.333   4.034   0.0001 *** 
#> B29    59.756     13.827   4.322   0.0000 *** 
#> B30    52.826     13.981   3.778   0.0002 *** 
#> B31    42.514     15.755   2.698   0.0072 ** 
#> B32    29.089     13.728   2.119   0.0346 * 
#> B33    13.096     13.863   0.945   0.3453     
#> B34    -3.870     13.334  -0.290   0.7717     
#> B35   -20.948     13.259  -1.580   0.1148     
#> B36   -36.462     14.613  -2.495   0.0129 * 
#> B37   -48.305     12.869  -3.754   0.0002 *** 
#> B38   -53.835     12.253  -4.394   0.0000 *** 
#> B39   -53.012     16.343  -3.244   0.0013 ** 
#> B40   -48.072     18.706  -2.570   0.0105 * 
#> B41   -41.820     33.376  -1.253   0.2108     
#> B42   -35.602    181.510  -0.196   0.8446     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> == Scale coefficients (log link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1      3.658      6.360   0.575   0.5655     
#> B2      3.640      1.224   2.973   0.0031 ** 
#> B3      3.621      0.726   4.990   0.0000 *** 
#> B4      3.603      0.500   7.202   0.0000 *** 
#> B5      3.585      0.420   8.536   0.0000 *** 
#> B6      3.567      0.487   7.331   0.0000 *** 
#> B7      3.549      0.478   7.424   0.0000 *** 
#> B8      3.531      0.437   8.076   0.0000 *** 
#> B9      3.513      0.442   7.949   0.0000 *** 
#> B10     3.495      0.398   8.784   0.0000 *** 
#> B11     3.477      0.463   7.514   0.0000 *** 
#> B12     3.459      0.454   7.624   0.0000 *** 
#> B13     3.441      0.463   7.433   0.0000 *** 
#> B14     3.423      0.441   7.752   0.0000 *** 
#> B15     3.405      0.375   9.069   0.0000 *** 
#> B16     3.387      0.436   7.766   0.0000 *** 
#> B17     3.368      0.483   6.979   0.0000 *** 
#> B18     3.350      0.456   7.355   0.0000 *** 
#> B19     3.332      0.436   7.638   0.0000 *** 
#> B20     3.314      0.440   7.530   0.0000 *** 
#> B21     3.296      0.476   6.925   0.0000 *** 
#> B22     3.278      0.413   7.942   0.0000 *** 
#> B23     3.260      0.403   8.080   0.0000 *** 
#> B24     3.242      0.504   6.439   0.0000 *** 
#> B25     3.224      0.451   7.155   0.0000 *** 
#> B26     3.206      0.415   7.720   0.0000 *** 
#> B27     3.188      0.467   6.821   0.0000 *** 
#> B28     3.170      0.456   6.956   0.0000 *** 
#> B29     3.152      0.418   7.538   0.0000 *** 
#> B30     3.134      0.432   7.258   0.0000 *** 
#> B31     3.115      0.493   6.322   0.0000 *** 
#> B32     3.097      0.437   7.092   0.0000 *** 
#> B33     3.079      0.449   6.852   0.0000 *** 
#> B34     3.061      0.442   6.926   0.0000 *** 
#> B35     3.043      0.446   6.824   0.0000 *** 
#> B36     3.025      0.502   6.023   0.0000 *** 
#> B37     3.007      0.450   6.678   0.0000 *** 
#> B38     2.989      0.437   6.848   0.0000 *** 
#> B39     2.971      0.591   5.024   0.0000 *** 
#> B40     2.953      0.685   4.309   0.0000 *** 
#> B41     2.935      1.235   2.376   0.0179 * 
#> B42     2.917      6.762   0.431   0.6664     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> ------------------------------------------------------------------
#> == Penalization parameters:
#> Location:      0.06 
#> Scale   : 5832938350.03 
#> Order of penalty matrix: 2 
#> 
#> NOTE: With P-Splines additive smoothing terms are added.
#> 1) Std. error for smoothers are only for the linear effect.
#> 2) Std. error for linear terms may be inaccurate.
#> ------------------------------------------------------------------
#> 
#> Number of observations               :     500 
#> Effective degrees of freedom for fit :   10.76 
#> Effective residual degrees of freedom:  489.24 
#> 
#> Log-likelihood :  -2355.99 
#> Global deviance:   4711.97 
#> AIC            :   4733.49 
#> SBC            :   4778.82 
#> ==================================================================
```

The optimization algorithm can be traced if `trace`is set to `TRUE`. A
detailed explanation of our implementation of the iteratively reweighted
least squares RS-algorithm use ?help(EstimateSplines) and read our
paper.

#### 4.2. Extracting P-spline Components

Let’s extract components of interest for the P-spline as with the
B-Spline estimation output (weights, predictions for location and scale
parameters, and the weighted basis matrix):

``` r
betas <- P_estimation$weights$location
P_penweighted_Z_loc <- P_estimation$weighted_basis$location
P_mu_hat <- fitted(P_estimation)$location
P_sigma_hat <- fitted(P_estimation)$scale

print(betas[1: 10])
#>  [1] 19.83718 22.42263 24.86229 26.44077 26.90400 26.79956 27.01412 27.73015
#>  [9] 28.34163 27.97911
print(P_penweighted_Z_loc[1:10, 1:10])
#>              B1        B2        B3          B4 B5 B6 B7 B8 B9 B10
#>  [1,] 3.3061963 14.948421  4.143715 0.000000000  0  0  0  0  0   0
#>  [2,] 2.6003892 14.820837  5.167895 0.002006044  0  0  0  0  0   0
#>  [3,] 2.0581965 14.504528  6.187112 0.013754374  0  0  0  0  0   0
#>  [4,] 0.9690753 12.845289  9.248022 0.166764388  0  0  0  0  0   0
#>  [5,] 0.8876167 12.625450  9.565466 0.196975557  0  0  0  0  0   0
#>  [6,] 0.8769499 12.595077  9.608420 0.201327440  0  0  0  0  0   0
#>  [7,] 0.6654700 11.901420 10.537982 0.312588121  0  0  0  0  0   0
#>  [8,] 0.2835752  9.900250 12.805669 0.769731893  0  0  0  0  0   0
#>  [9,] 0.2082289  9.266336 13.422144 0.962057691  0  0  0  0  0   0
#> [10,] 0.2003983  9.191481 13.491999 0.986473157  0  0  0  0  0   0
print(P_mu_hat[1:10])
#>  [1] 22.39833 22.59113 22.76359 23.22915 23.27551 23.28177 23.41746 23.75923
#>  [9] 23.85877 23.87035
```

#### 4.3. Visualizing Penalized Basis Functions

You can not only plot the regular untransformed basis functions but also
the weighted and weighted penalized versions of them. We visualize the
penalized weighted basis functions for the linear predictor of $\mu$:

``` r
PlotBasisCurves(P_penweighted_Z_loc)
```

<img src="man/figures/README-Visualize_P_penw_Z-1.png" width="90%" height="90%" />

#### 4.4. Visualizing P-spline

Visualize the P-spline with confidence intervals:

``` r
P_plot <-   
  PlotSplines(P_estimation = 
              P_estimation,
              CI = TRUE, 
              level = 0.95, 
                     legend = TRUE)
P_plot
```

<img src="man/figures/README-VisualizeP-1.png" width="90%" height="90%" />

#### 4.5 Generic R functions for estimation outputs

On our estimation outputs of class `SplineEstimation` generic functions
like `AIC`, `logLik`, `coef`, `deviance`, `residuals`, `predict`, and
`summary` can be applied. See examples:

``` r
print(AIC(B_estimation))
#> [1] 4813.1
print(AIC(P_estimation))
#> [1] 4733.487
print(residuals(P_estimation)[1:10])
#>         1         2         3         4         5         6         7         8 
#> -35.97662  13.23495 -35.82129 -88.04836 -30.53797 -20.49648  16.66314  45.03136 
#>         9        10 
#> -11.91532  47.36944
print(predict(P_estimation)$scale[1:10])
#>  [1] 38.07310 38.02021 37.97269 37.84282 37.82972 37.82794 37.78936 37.69045
#>  [9] 37.66108 37.65764
```

Due to overfitting, the AIC of the B-Spline estimation is slightly
higher. However, the fitted values for location and scale are not very
smooth and thus bad for performing predictions. Further, this means that
B-Spline results are less generalizable.

### 5. Graphical comparison of B- and P-Splines as well as the DGP

Finally, let’s compare estimated location and scale of B- and P-splines:

``` r
PlotSplines(B_estimation = B_estimation,
            P_estimation = P_estimation, 
            CI = TRUE, level = 0.95, legend = TRUE,
            show_B = TRUE, show_P = TRUE,
            show_DGP = FALSE,
            show_data = TRUE) 
```

<img src="man/figures/README-VisCompareBP-1.png" width="90%" height="90%" />

Since our data is generated from the `GenerateData()` function, we know
the underlying data generating process of our Splines. You can easily
compare the estimated P-Spline’s location and scale with the function
values and tolerance interval of the underlying DGP:

``` r
PlotSplines(B_estimation = B_estimation,
            P_estimation = P_estimation, 
            CI = TRUE, level = 0.95, legend = TRUE,
            show_B = FALSE, show_P = TRUE,
            show_DGP = TRUE, data = data,
            show_data = TRUE) 
```

<img src="man/figures/README-VisComparePDGP-1.png" width="90%" height="90%" />

What a fantastic fit!

# Final word

We hope you can solve some of your statistical problems and programming
tasks with the help of our package. Have fun playing around with its
functionalities!

Laura Böhme, Leon Löppert
