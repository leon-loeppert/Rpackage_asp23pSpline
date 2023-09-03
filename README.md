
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
set.seed(90)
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
#>  [2,] 0.14082995 0.6637669 0.1953761 2.712912e-05  0  0  0  0  0   0
#>  [3,] 0.13239805 0.6614131 0.2061217 6.714909e-05  0  0  0  0  0   0
#>  [4,] 0.10726602 0.6492779 0.2430312 4.249563e-04  0  0  0  0  0   0
#>  [5,] 0.10298477 0.6463156 0.2501565 5.431287e-04  0  0  0  0  0   0
#>  [6,] 0.09696667 0.6416348 0.2606474 7.511823e-04  0  0  0  0  0   0
#>  [7,] 0.08637410 0.6317607 0.2805957 1.269592e-03  0  0  0  0  0   0
#>  [8,] 0.05570478 0.5873483 0.3521707 4.776302e-03  0  0  0  0  0   0
#>  [9,] 0.02433221 0.4955783 0.4624025 1.768706e-02  0  0  0  0  0   0
#> [10,] 0.01259949 0.4296778 0.5256781 3.204462e-02  0  0  0  0  0   0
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
#> Type: 'lmls-Package' | Iterations: 8 
#> 
#> == Deviance residuals:
#>       Min.    1st Qu.     Median    3rd Qu.        Max 
#> -95.378899 -11.929796   0.478242  12.643531  81.928850 
#> 
#> == Location coefficients (identity link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1   -167.954     63.725  -2.636   0.0087 ** 
#> B2     48.437     15.973   3.032   0.0026 ** 
#> B3    -23.621      7.545  -3.131   0.0019 ** 
#> B4     28.355      6.863   4.132   0.0000 *** 
#> B5     -5.744      8.129  -0.707   0.4802     
#> B6      9.348      6.113   1.529   0.1270     
#> B7      7.743      5.809   1.333   0.1833     
#> B8      9.382      6.696   1.401   0.1619     
#> B9     19.077      7.186   2.655   0.0082 ** 
#> B10     7.268      6.724   1.081   0.2803     
#> B11    28.991      6.456   4.490   0.0000 *** 
#> B12   -13.210      7.962  -1.659   0.0978 . 
#> B13    17.685      7.307   2.420   0.0159 * 
#> B14     3.295      8.868   0.372   0.7104     
#> B15   -13.995     14.436  -0.969   0.3329     
#> B16    -4.407     11.939  -0.369   0.7122     
#> B17   -24.896     13.903  -1.791   0.0741 . 
#> B18   -31.138     13.274  -2.346   0.0195 * 
#> B19   -24.770     11.175  -2.217   0.0272 * 
#> B20   -42.324     11.130  -3.803   0.0002 *** 
#> B21   -41.526     10.811  -3.841   0.0001 *** 
#> B22   -27.759      8.474  -3.276   0.0011 ** 
#> B23   -43.279     12.196  -3.548   0.0004 *** 
#> B24   -50.289     15.016  -3.349   0.0009 *** 
#> B25   -36.144     17.276  -2.092   0.0370 * 
#> B26   -17.007     15.439  -1.102   0.2713     
#> B27   -19.334     18.564  -1.041   0.2983     
#> B28    17.868     19.404   0.921   0.3577     
#> B29    11.922     18.455   0.646   0.5187     
#> B30    22.683     21.302   1.065   0.2876     
#> B31    49.380     24.034   2.055   0.0405 * 
#> B32    36.163     19.598   1.845   0.0657 . 
#> B33    31.454     22.565   1.394   0.1641     
#> B34    21.507     17.726   1.213   0.2257     
#> B35     7.031     15.037   0.468   0.6403     
#> B36    54.565     19.031   2.867   0.0044 ** 
#> B37    -8.700     21.878  -0.398   0.6911     
#> B38     9.465     21.175   0.447   0.6551     
#> B39    -5.258     23.638  -0.222   0.8241     
#> B40   -54.299     40.430  -1.343   0.1800     
#> B41     1.481     79.763   0.019   0.9852     
#> B42  -445.483    342.392  -1.301   0.1939     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> == Scale coefficients (log link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1    -23.688      6.709  -3.531   0.0005 *** 
#> B2      6.684      1.357   4.927   0.0000 *** 
#> B3      0.718      0.712   1.008   0.3139     
#> B4      2.490      0.573   4.346   0.0000 *** 
#> B5      2.773      0.503   5.519   0.0000 *** 
#> B6      1.983      0.445   4.456   0.0000 *** 
#> B7      2.333      0.397   5.880   0.0000 *** 
#> B8      2.658      0.378   7.025   0.0000 *** 
#> B9      2.607      0.410   6.354   0.0000 *** 
#> B10     2.370      0.440   5.382   0.0000 *** 
#> B11     1.890      0.444   4.262   0.0000 *** 
#> B12     3.123      0.428   7.305   0.0000 *** 
#> B13     2.240      0.433   5.171   0.0000 *** 
#> B14     2.235      0.459   4.870   0.0000 *** 
#> B15     3.516      0.561   6.270   0.0000 *** 
#> B16     2.547      0.453   5.624   0.0000 *** 
#> B17     3.605      0.434   8.299   0.0000 *** 
#> B18     2.685      0.477   5.624   0.0000 *** 
#> B19     3.082      0.400   7.713   0.0000 *** 
#> B20     2.933      0.402   7.288   0.0000 *** 
#> B21     3.278      0.428   7.652   0.0000 *** 
#> B22     1.789      0.393   4.554   0.0000 *** 
#> B23     3.916      0.405   9.676   0.0000 *** 
#> B24     2.868      0.454   6.317   0.0000 *** 
#> B25     3.329      0.487   6.839   0.0000 *** 
#> B26     3.380      0.426   7.938   0.0000 *** 
#> B27     2.755      0.528   5.219   0.0000 *** 
#> B28     4.068      0.446   9.127   0.0000 *** 
#> B29     2.822      0.512   5.509   0.0000 *** 
#> B30     3.440      0.584   5.887   0.0000 *** 
#> B31     2.978      0.669   4.452   0.0000 *** 
#> B32     3.473      0.481   7.220   0.0000 *** 
#> B33     3.522      0.503   6.995   0.0000 *** 
#> B34     3.440      0.408   8.425   0.0000 *** 
#> B35     3.329      0.365   9.123   0.0000 *** 
#> B36     3.327      0.463   7.192   0.0000 *** 
#> B37     3.491      0.513   6.800   0.0000 *** 
#> B38     3.339      0.512   6.518   0.0000 *** 
#> B39     3.246      0.560   5.797   0.0000 *** 
#> B40     3.607      0.830   4.344   0.0000 *** 
#> B41     4.856      1.477   3.287   0.0011 ** 
#> B42    -4.010      6.815  -0.588   0.5566     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Number of obervations      :     500 
#> Degrees of freedom for fit :   84.00 
#> Residual degrees of freedom:  416.00 
#> 
#> Log-likelihood :  -2174.77 
#> Global deviance:   4349.53 
#> AIC            :   4517.53 
#> SBC            :   4355.75 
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
#>        Z.B1        Z.B2        Z.B3        Z.B4        Z.B5        Z.B6 
#> -167.953822   48.437264  -23.620673   28.355269   -5.743734    9.347605 
#>        Z.B7        Z.B8        Z.B9       Z.B10 
#>    7.742642    9.382437   19.077090    7.268451
print(B_weighted_Z_loc[1:10, 1:10])
#>               B1       B2         B3           B4 B5 B6 B7 B8 B9 B10
#>  [1,] -27.992304 32.29151  -3.936779 0.0000000000  0  0  0  0  0   0
#>  [2,] -23.652928 32.15105  -4.614914 0.0007692536  0  0  0  0  0   0
#>  [3,] -22.236759 32.03704  -4.868733 0.0019040304  0  0  0  0  0   0
#>  [4,] -18.015739 31.44924  -5.740559 0.0120497508  0  0  0  0  0   0
#>  [5,] -17.296686 31.30576  -5.908864 0.0154005599  0  0  0  0  0   0
#>  [6,] -16.285923 31.07903  -6.156666 0.0212999756  0  0  0  0  0   0
#>  [7,] -14.506861 30.60076  -6.627858 0.0359996106  0  0  0  0  0   0
#>  [8,]  -9.355830 28.44954  -8.318508 0.1354333274  0  0  0  0  0   0
#>  [9,]  -4.086687 24.00446 -10.922257 0.5015212969  0  0  0  0  0   0
#> [10,]  -2.116132 20.81242 -12.416870 0.9086337034  0  0  0  0  0   0
print(B_mu_hat[1:10])
#>         1         2         3         4         5         6         7         8 
#>  0.362427  3.883977  4.933455  7.704995  8.115612  8.657743  9.502039 10.910638 
#>         9        10 
#>  9.497032  7.188050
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
#> Algorithm converged after 4 outer iterations.
#> 
#> == Deviance residuals:
#>       Min.    1st Qu.     Median    3rd Qu.        Max 
#> -89.349736 -13.228847   0.542678  13.277864  78.051891 
#> 
#> == Location coefficients (identity link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1      4.444     96.170   0.046   0.9632     
#> B2      4.869     19.619   0.248   0.8041     
#> B3      5.161     10.498   0.492   0.6232     
#> B4      5.268      8.644   0.609   0.5425     
#> B5      5.059      7.967   0.635   0.5257     
#> B6      6.184      7.302   0.847   0.3974     
#> B7      8.586      6.755   1.271   0.2043     
#> B8     11.479      6.734   1.705   0.0889 . 
#> B9     13.704      7.636   1.795   0.0733 . 
#> B10    13.825      8.495   1.627   0.1043     
#> B11    11.739      8.970   1.309   0.1912     
#> B12     8.355      8.931   0.935   0.3500     
#> B13     5.247      9.472   0.554   0.5798     
#> B14     0.502     10.551   0.048   0.9620     
#> B15    -5.813     13.316  -0.437   0.6626     
#> B16   -12.711     11.044  -1.151   0.2503     
#> B17   -20.042     11.083  -1.808   0.0712 . 
#> B18   -26.746     12.611  -2.121   0.0344 * 
#> B19   -32.296     11.035  -2.927   0.0036 ** 
#> B20   -36.599     11.585  -3.159   0.0017 ** 
#> B21   -38.884     12.727  -3.055   0.0024 ** 
#> B22   -39.620     12.042  -3.290   0.0011 ** 
#> B23   -40.047     12.778  -3.134   0.0018 ** 
#> B24   -38.305     14.995  -2.555   0.0109 * 
#> B25   -32.088     16.530  -1.941   0.0528 . 
#> B26   -21.742     15.018  -1.448   0.1483     
#> B27    -9.001     19.247  -0.468   0.6402     
#> B28     4.276     16.734   0.256   0.7984     
#> B29    16.148     19.835   0.814   0.4160     
#> B30    25.417     23.378   1.087   0.2775     
#> B31    31.302     27.775   1.127   0.2603     
#> B32    33.224     20.428   1.626   0.1045     
#> B33    31.741     22.175   1.431   0.1530     
#> B34    28.385     18.395   1.543   0.1235     
#> B35    24.344     16.929   1.438   0.1511     
#> B36    19.059     22.144   0.861   0.3898     
#> B37    10.865     25.148   0.432   0.6659     
#> B38    -0.530     26.038  -0.020   0.9838     
#> B39   -14.946     29.097  -0.514   0.6077     
#> B40   -31.719     44.155  -0.718   0.4729     
#> B41   -49.656     79.738  -0.623   0.5337     
#> B42   -67.768    370.444  -0.183   0.8549     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> == Scale coefficients (log link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1      2.250      6.709   0.335   0.7374     
#> B2      2.291      1.357   1.689   0.0919 . 
#> B3      2.331      0.712   3.275   0.0011 ** 
#> B4      2.372      0.573   4.140   0.0000 *** 
#> B5      2.412      0.503   4.800   0.0000 *** 
#> B6      2.453      0.445   5.511   0.0000 *** 
#> B7      2.493      0.397   6.282   0.0000 *** 
#> B8      2.534      0.378   6.696   0.0000 *** 
#> B9      2.575      0.410   6.275   0.0000 *** 
#> B10     2.615      0.440   5.941   0.0000 *** 
#> B11     2.656      0.444   5.989   0.0000 *** 
#> B12     2.697      0.428   6.308   0.0000 *** 
#> B13     2.737      0.433   6.320   0.0000 *** 
#> B14     2.778      0.459   6.053   0.0000 *** 
#> B15     2.818      0.561   5.024   0.0000 *** 
#> B16     2.857      0.453   6.308   0.0000 *** 
#> B17     2.896      0.434   6.666   0.0000 *** 
#> B18     2.934      0.477   6.144   0.0000 *** 
#> B19     2.971      0.400   7.436   0.0000 *** 
#> B20     3.008      0.402   7.474   0.0000 *** 
#> B21     3.044      0.428   7.105   0.0000 *** 
#> B22     3.079      0.393   7.836   0.0000 *** 
#> B23     3.114      0.405   7.695   0.0000 *** 
#> B24     3.148      0.454   6.935   0.0000 *** 
#> B25     3.182      0.487   6.537   0.0000 *** 
#> B26     3.215      0.426   7.551   0.0000 *** 
#> B27     3.248      0.528   6.153   0.0000 *** 
#> B28     3.280      0.446   7.359   0.0000 *** 
#> B29     3.311      0.512   6.462   0.0000 *** 
#> B30     3.342      0.584   5.719   0.0000 *** 
#> B31     3.372      0.669   5.041   0.0000 *** 
#> B32     3.402      0.481   7.072   0.0000 *** 
#> B33     3.432      0.503   6.817   0.0000 *** 
#> B34     3.462      0.408   8.478   0.0000 *** 
#> B35     3.491      0.365   9.568   0.0000 *** 
#> B36     3.520      0.463   7.611   0.0000 *** 
#> B37     3.550      0.513   6.914   0.0000 *** 
#> B38     3.579      0.512   6.986   0.0000 *** 
#> B39     3.609      0.560   6.446   0.0000 *** 
#> B40     3.638      0.830   4.382   0.0000 *** 
#> B41     3.668      1.477   2.483   0.0134 * 
#> B42     3.697      6.815   0.543   0.5877     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> ------------------------------------------------------------------
#> == Penalization parameters:
#> Location:      0.06 
#> Scale   : 122394.44 
#> Order of penalty matrix: 2 
#> 
#> NOTE: With P-Splines additive smoothing terms are added.
#> 1) Std. error for smoothers are only for the linear effect.
#> 2) Std. error for linear terms may be inaccurate.
#> ------------------------------------------------------------------
#> 
#> Number of observations               :     500 
#> Effective degrees of freedom for fit :   12.04 
#> Effective residual degrees of freedom:  487.96 
#> 
#> Log-likelihood :  -2214.55 
#> Global deviance:   4429.10 
#> AIC            :   4453.19 
#> SBC            :   4503.95 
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
#>  [1]  4.443921  4.869073  5.161486  5.267989  5.059301  6.184361  8.585760
#>  [8] 11.479451 13.704300 13.824584
print(P_penweighted_Z_loc[1:10, 1:10])
#>               B1       B2        B3           B4 B5 B6 B7 B8 B9 B10
#>  [1,] 0.74065351 3.246049 0.8602476 0.0000000000  0  0  0  0  0   0
#>  [2,] 0.62583718 3.231929 1.0084308 0.0001429159  0  0  0  0  0   0
#>  [3,] 0.58836649 3.220469 1.0638941 0.0003537407  0  0  0  0  0   0
#>  [4,] 0.47668175 3.161382 1.2544019 0.0022386654  0  0  0  0  0   0
#>  [5,] 0.45765620 3.146958 1.2911791 0.0028611961  0  0  0  0  0   0
#>  [6,] 0.43091224 3.124167 1.3453278 0.0039572203  0  0  0  0  0   0
#>  [7,] 0.38383969 3.076089 1.4482905 0.0066881949  0  0  0  0  0   0
#>  [8,] 0.24754763 2.859842 1.8177239 0.0251615082  0  0  0  0  0   0
#>  [9,] 0.10813042 2.413007 2.3866838 0.0931752357  0  0  0  0  0   0
#> [10,] 0.05599112 2.092133 2.7132799 0.1688106966  0  0  0  0  0   0
print(P_mu_hat[1:10])
#>  [1] 4.846950 4.866340 4.873083 4.894704 4.898655 4.904364 4.914907 4.950275
#>  [9] 5.000996 5.030215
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
#> [1] 4517.533
print(AIC(P_estimation))
#> [1] 4453.192
print(residuals(P_estimation)[1:10])
#>          1          2          3          4          5          6          7 
#>  -4.391172  -2.874082   6.455777  -9.019888  -4.302475  10.879405   6.669140 
#>          8          9         10 
#> -17.680509  -9.769546  30.250616
print(predict(P_estimation)$scale[1:10])
#>  [1]  9.883363  9.905183  9.912890  9.938049  9.942723  9.949522  9.962220
#>  [8] 10.006279 10.074173 10.116467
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
