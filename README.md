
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
process not only models varying location (= mean or $\mathbf{\mu}$) but
also scale (= standard deviation or $\mathbf{\sigma}$) across the data.
The foundation of estimating the non-linear effect of one covariate on a
gaussian response with Splines is the implementation of basis functions
via `GenerateBasis()`. Although a function is provided to generate the
data, it is possible and also desirable to upload your own data set.

The main function of our package `EstimateSplines()` integrates these
calculations and allows the user to fit a B-Spline or P-Spline model for
the data provided. The optimization algorithm in the B-Spline fitting
implements the *Fisher-Scoring algorithm* together with *Weighted Least
Squares* also used by *Hannes Riebl’s* (<hriebl@uni-goettingen.de>)
*lmls*-package (see [Riebl, H.,
2022](https://cran.r-project.org/web/packages/lmls/vignettes/lmls.pdf)).
Our P-Spline optimization algorithm is an adapted version of the so
called *RS-algorithm* by [Stasinopoulos et al.;
2017](https://doi.org/10.1201/b21973). Basically, this is an
*iteratively reweighted least squares algorithm*, where the vector of
$\mathbf{\mu}$ and $\mathbf{\sigma}$ are alternately optimized while the
other parameter is held constant, respectively. After each of these so
called *inner iterations* an additional optimization of the penalty
parameter $\lambda$ is performed by minimizing target function
(*GCV*/*MSE* or *GAIC*). The maximum-likelihood optimization stops when
the outer global deviance, based on the log-likelihood for the normal
distribution, converges. The model outputs are of class
`SplineEstimation` and not only list fitted values for location and
scale but also other desired metrics like the weights in the linear
predictor based on weighted basis matrices, goodness of fit measures,
degrees of freedom, variance-covariance matrices, residuals and many
more.

We round off our package with functions based on the `ggplot2` library
that allow plotting the results of the functions above. The function
`PlotBasisCurves()` lets the user plot original, weighted and penalized
basis matrices. With `PlotSplines()`, our main function, we integrate a
generic plotting function for B- and P-Splines, the data as well as its
underlying data generating process.

To examine statistical properties of our functions we also perform a
simulation study that assesses *bias*, *MSE*, and *emprical standard
deviation* of the estimates for $\mathbf{\mu}$ and $\mathbf{\mu}$
compared to their population values. The setting of the simulation study
includes varying data generating functions and number of observations
used for estimation.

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
#> Lade nötiges Paket: cowplot
```

## Guide and Code Examples

In this guide, we will give you a more detailed walk through our package
and its various functionalities with additional explanations and code
examples.

### 1. Data Generation and Visualization

#### 1.1. Data Simulation

Let’s start by simulating some data for your analysis. We generate a
dataset with 500 observations and store the explanatory variable `x` and
the response `y` as objects in the environment. Of course, you can also
take your own datasets, but note that only one covariate may be
included. However, using fewer than 50 observations is not recommended.

``` r
set.seed(9)
data <- GenerateData(
  n = 500,
  randomness = TRUE,
  min = 0,
  max = 25,
  sorted = TRUE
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
data. Further, we decide for an intial value of `m` = 30 knots. Using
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
m <- 30
l <- 3
```

#### 2.2. Creating Basis Matrix

Now, let’s create the basis matrix using the specified parameters and
equidistant knots:

``` r
Z <- CreateBasis(z, a, b, m, l, quantile_based = FALSE)

print(Z[1:10, 1:5])
#>               B1        B2        B3           B4 B5
#>  [1,] 0.16666667 0.6666667 0.1666667 0.000000e+00  0
#>  [2,] 0.14796770 0.6651836 0.1868389 9.803705e-06  0
#>  [3,] 0.13255757 0.6614649 0.2059114 6.614007e-05  0
#>  [4,] 0.11881676 0.6558941 0.2250868 2.023171e-04  0
#>  [5,] 0.09994362 0.6440285 0.2553863 6.416096e-04  0
#>  [6,] 0.07113424 0.6131562 0.3131953 2.514271e-03  0
#>  [7,] 0.05897107 0.5935265 0.3433225 4.179910e-03  0
#>  [8,] 0.05598750 0.5879002 0.3513906 4.721630e-03  0
#>  [9,] 0.02705195 0.5070309 0.4502680 1.564918e-02  0
#> [10,] 0.01908414 0.4701134 0.4881162 2.268628e-02  0
```

#### 2.3. Visualizing Basis Functions

You can visualize the untransformed basis functions as follows:

``` r
PlotBasisCurves(Z, legend = FALSE)
```

<img src="man/figures/README-VisualizeBasis-1.png" width="90%" height="90%" />

### 3. B-Splines

#### 3.1. Estimating B-Spline

Next, we’ll estimate the B-Spline with location and scale components and
get an overview over the estimation output:

``` r
modelB <- 
  EstimateSplines(
    z, y,    
    penalized = FALSE,
    knots = m, 
    degree = l,
    quantile_based = FALSE,
    init_method = "WLS",
    trace = TRUE
    )
#> 
#> ==============================================================
#>            - B-Spline optimization algorithm -
#> ==============================================================
#> Initialization: "WLS"
#> Method: "Fisher Scoring with WLS"
#> Using 32 basis functions of degree 3 based on 30 knots. 
#> --------------------------------------------------------------
#> Starting global deviance = 4544.86 
#> --------------------------------------------------------------
#> Iteration 1:
#>  Updating gamma and sigma | Global deviance: 4560.68 (15.82)
#>  Updating beta and mu     | Global deviance: 4558.31 (-2.37)
#> --------------------------------------------------------------
#> Iteration 2:
#>  Updating gamma and sigma | Global deviance: 4516.30 (-42.01)
#>  Updating beta and mu     | Global deviance: 4516.07 (-0.23)
#> --------------------------------------------------------------
#> Iteration 3:
#>  Updating gamma and sigma | Global deviance: 4498.49 (-17.58)
#>  Updating beta and mu     | Global deviance: 4498.32 (-0.17)
#> --------------------------------------------------------------
#> Iteration 4:
#>  Updating gamma and sigma | Global deviance: 4489.83 (-8.49)
#>  Updating beta and mu     | Global deviance: 4489.76 (-0.07)
#> --------------------------------------------------------------
#> Iteration 5:
#>  Updating gamma and sigma | Global deviance: 4485.85 (-3.91)
#>  Updating beta and mu     | Global deviance: 4485.81 (-0.03)
#> --------------------------------------------------------------
#> Iteration 6:
#>  Updating gamma and sigma | Global deviance: 4484.11 (-1.70)
#>  Updating beta and mu     | Global deviance: 4484.10 (-0.02)
#> --------------------------------------------------------------
#> Iteration 7:
#>  Updating gamma and sigma | Global deviance: 4482.86 (-1.23)
#>  Updating beta and mu     | Global deviance: 4482.84 (-0.02)
#> --------------------------------------------------------------
#> Iteration 8:
#>  Updating gamma and sigma | Global deviance: 4482.15 (-0.69)
#>  Updating beta and mu     | Global deviance: 4482.13 (-0.02)
#> --------------------------------------------------------------
#> Iteration 9:
#>  Updating gamma and sigma | Global deviance: 4481.90 (-0.23)
#>  Updating beta and mu     | Global deviance: 4481.87 (-0.02)
#> --------------------------------------------------------------
#> Iteration 10:
#>  Updating gamma and sigma | Global deviance: 4481.84 (-0.03)
#>  Updating beta and mu     | Global deviance: 4481.84 (-0.01)
#> -------------------------------------------------------------- 
#> Model converged after 10 iterations. 
#> Final global deviance: 4481.8377 
#> ==============================================================
#> Time elapsed: [0.31s]

summary(modelB)
#> ==================================================================
#> ---------------   asp23pSpline Estimation Output   ---------------
#> ==================================================================
#> 
#> Estimation type: 'B-Spline' | Family: 'Normal' | Method: 'ML'
#> 
#> == Basis:
#> Knots: 30 (equidistant)
#> Degree: 3 | Basis functions: 32
#> 
#> == Algorithm:
#> Type: '(Quasi)-Fisher-Scoring / WLS' | Initialization: 'WLS'
#> Algorithm converged after 10 iterations.
#> 
#> == Deviance residuals:
#>       Min.    1st Qu.     Median    3rd Qu.        Max 
#> -81.215888 -14.178769  -0.676836  13.403346  81.265427 
#> 
#> == Location coefficients for basis (identity link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1    -75.916    203.404  -0.373   0.7092     
#> B2     36.961     37.438   0.987   0.3241     
#> B3    -18.729     22.633  -0.828   0.4084     
#> B4     -0.080     24.678  -0.003   0.9974     
#> B5     30.436     21.170   1.438   0.1512     
#> B6      6.315     19.774   0.319   0.7496     
#> B7     40.812     16.872   2.419   0.0160 * 
#> B8     18.241     14.303   1.275   0.2029     
#> B9     42.740     17.759   2.407   0.0165 * 
#> B10    12.021     17.105   0.703   0.4826     
#> B11    37.449     21.538   1.739   0.0828 . 
#> B12    46.959     17.055   2.753   0.0061 ** 
#> B13    30.112     13.045   2.308   0.0215 * 
#> B14    52.123     15.294   3.408   0.0007 *** 
#> B15    16.130     14.452   1.116   0.2650     
#> B16    23.898     14.433   1.656   0.0985 . 
#> B17    24.362     12.951   1.881   0.0606 . 
#> B18    -1.478     10.362  -0.143   0.8866     
#> B19     4.479      9.947   0.450   0.6527     
#> B20   -17.521     11.270  -1.555   0.1208     
#> B21   -16.346     11.265  -1.451   0.1475     
#> B22   -14.388      7.551  -1.906   0.0574 . 
#> B23   -14.235      7.483  -1.902   0.0578 . 
#> B24   -10.680      6.902  -1.547   0.1225     
#> B25    -5.489      7.542  -0.728   0.4671     
#> B26    -0.862     10.018  -0.086   0.9315     
#> B27    26.869      7.113   3.777   0.0002 *** 
#> B28    25.295      7.129   3.548   0.0004 *** 
#> B29    43.189      6.684   6.461   0.0000 *** 
#> B30    60.440      8.258   7.319   0.0000 *** 
#> B31    83.516     15.577   5.362   0.0000 *** 
#> B32    93.827     94.335   0.995   0.3205     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> == Scale coefficients for basis (log link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1      5.831      5.344   1.091   0.2758     
#> B2      3.157      1.052   3.001   0.0028 ** 
#> B3      2.504      0.598   4.184   0.0000 *** 
#> B4      4.602      0.442  10.411   0.0000 *** 
#> B5      2.886      0.481   6.004   0.0000 *** 
#> B6      3.917      0.395   9.921   0.0000 *** 
#> B7      3.514      0.375   9.379   0.0000 *** 
#> B8      3.008      0.344   8.750   0.0000 *** 
#> B9      4.001      0.351  11.407   0.0000 *** 
#> B10     3.035      0.378   8.028   0.0000 *** 
#> B11     4.162      0.428   9.736   0.0000 *** 
#> B12     2.973      0.422   7.050   0.0000 *** 
#> B13     3.201      0.340   9.416   0.0000 *** 
#> B14     3.675      0.377   9.738   0.0000 *** 
#> B15     2.736      0.425   6.441   0.0000 *** 
#> B16     3.486      0.398   8.769   0.0000 *** 
#> B17     3.252      0.384   8.467   0.0000 *** 
#> B18     2.891      0.380   7.618   0.0000 *** 
#> B19     2.794      0.382   7.314   0.0000 *** 
#> B20     3.041      0.395   7.691   0.0000 *** 
#> B21     3.464      0.417   8.308   0.0000 *** 
#> B22     2.115      0.380   5.563   0.0000 *** 
#> B23     2.852      0.390   7.306   0.0000 *** 
#> B24     2.273      0.392   5.796   0.0000 *** 
#> B25     2.618      0.380   6.882   0.0000 *** 
#> B26     3.185      0.440   7.238   0.0000 *** 
#> B27     2.119      0.379   5.583   0.0000 *** 
#> B28     3.001      0.354   8.466   0.0000 *** 
#> B29     2.309      0.384   6.005   0.0000 *** 
#> B30     2.571      0.494   5.203   0.0000 *** 
#> B31     2.037      0.956   2.131   0.0336 * 
#> B32     5.198      5.385   0.965   0.3349     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Number of obervations      :     500 
#> Degrees of freedom for fit :   64.00 
#> Residual degrees of freedom:  436.00 
#> 
#> Log-likelihood :  -2240.92 
#> Global deviance:   4481.84 
#> AIC            :   4609.84 
#> SBC            :   4879.57 
#> ==================================================================
```

Note that for the outputs of the `EstimateSplines()` function, we
defined our own class:

``` r
class(modelB)
#> [1] "SplineEstimation"
```

The B-Spline optimization is performed using the Fisher-Scoring
algorithm from the `lmls`-package available on CRAN.

#### 3.2. Extracting B-Spline Components

In the `SplineEstimation` output all the information about the
estimation is stored.

Now lets extract the $\mathbf{\beta}$ weights, the weighted basis matrix
and the fitted values for $\mathbf{\mu}$, which are the most interesting
components of the B-Spline estimation:

``` r
betas <- coef(modelB, "location")
B_weighted_Z_loc <- modelB$weighted_basis$location
B_mu_hat <- fitted(modelB, "location")

print(betas[1:5])
#> [1] -75.9157649  36.9611330 -18.7290368  -0.0803637  30.4361017
print(B_weighted_Z_loc[1:10, 1:5])
#>               B1       B2        B3            B4 B5
#>  [1,] -12.652627 24.64076 -3.121506  0.000000e+00  0
#>  [2,] -11.233081 24.58594 -3.499313 -7.878620e-07  0
#>  [3,] -10.063210 24.44849 -3.856522 -5.315261e-06  0
#>  [4,]  -9.020065 24.24259 -4.215659 -1.625895e-05  0
#>  [5,]  -7.587296 23.80402 -4.783139 -5.156212e-05  0
#>  [6,]  -5.400210 22.66295 -5.865846 -2.020561e-04  0
#>  [7,]  -4.476834 21.93741 -6.430100 -3.359130e-04  0
#>  [8,]  -4.250334 21.72946 -6.581208 -3.794476e-04  0
#>  [9,]  -2.053670 18.74044 -8.433086 -1.257626e-03  0
#> [10,]  -1.448787 17.37592 -9.141946 -1.823153e-03  0
print(B_mu_hat[1:5])
#> [1]  8.903421  9.879271 10.545896 11.016819 11.434542
```

You can not only visualize normal basis functions, but also the weighted
basis functions with the functions provided in our package:

``` r
PlotBasisCurves(B_weighted_Z_loc, legend = FALSE)
```

<img src="man/figures/README-plotB_weighted-1.png" width="90%" height="90%" />

Just in case the initial number of knots `m` was set to high and a
warning due to a numerical computation error gets printed to the
console, our algorithm automatically reduces the number of knots `m`
used for the creation of basis functions and re-runs the optimization
procedure until there it is mathematically solvable. You can get the
adjusted `Z` matrix and its number of knots `m` in the output list of
your `SplineEstimation` object.

``` r
 Z <- modelB$basis_matrix$Z
 m <- modelB$basis_matrix$knots$m
 
 dim(Z)
#> [1] 500  32
 print(m)
#> [1] 30
```

You can see that this is not the case here.

#### 3.3. Visualizing B-Splines

You can visualize the B-Splines with confidence intervals:

``` r
plotB <-   
  PlotSplines(
    model1 = modelB,
    CI = TRUE, 
    level = 0.95, 
    legend = TRUE
  )
plotB
```

<img src="man/figures/README-plotB-1.png" width="90%" height="90%" />

You can see that the P-Spline clearly overfits the data. This is why we
introduce the smoothness penalty term and provide a solution to estimate
a smoother curve through the data. This also means that the resulting
P-Spline can be better generalised and is therefore not only applicable
to these specific data points.

### 4. P-Splines

#### 4.1. Estimating P-Spline

Now, let’s estimate the P-Spline with location and scale components and
show an overview over the estimation results:

``` r
modelP <-       
  EstimateSplines(
    z, y,
    penalized = TRUE,
    knots = m,
    degree = l,                      
    quantile_based = FALSE,
    init_method = "PWLS",            
    lambda_criterion = "GAIC",       
    trace = TRUE)
#> 
#> Optimization algorithm initialized with PWLS results using 32 basis functions of degree 3 based on 30 knots.
#> 
#> ==============================================================
#>           Starting outer optimization - Iteration 1 
#> ==============================================================
#>  Starting global deviance = 4541.12 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of mu while keeping sigma constant
#> ---------------------------------------------------------------------------
#>  It. 1:    Global deviance: 4541.12 | Deviance change: 0.00
#>  Mu converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for mu by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.10...
#>  => Optimal lambda: 0.30 | GAIC = 516.85 
#>  Updating beta and mu...
#>  Global deviance: 4543.41 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of sigma while keeping mu constant
#> ---------------------------------------------------------------------------
#>  It. 1:    Global deviance: 4531.75 | Deviance change: -11.66
#>  It. 2:    Global deviance: 4528.70 | Deviance change: -3.05
#>  It. 3:    Global deviance: 4528.02 | Deviance change: -0.69
#>  It. 4:    Global deviance: 4527.77 | Deviance change: -0.25
#>  It. 5:    Global deviance: 4527.66 | Deviance change: -0.11
#>  It. 10:   Global deviance: 4527.25 | Deviance change: -0.07
#>  It. 15:   Global deviance: 4527.00 | Deviance change: -0.04
#>  Sigma converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for sigma by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 500.00...
#>  => Optimal lambda: 500.00 | GAIC = 511.71 
#>  Updating gamma and sigma...
#>  Global deviance: 4526.59 
#> 
#> ---------------------------------------------------------------------------
#> Finished outer it. 1 
#> Global deviance = 4526.59 | Deviance change: -14.52 | Model not converged!
#> ---------------------------------------------------------------------------
#> 
#> 
#> ==============================================================
#>           Starting outer optimization - Iteration 2 
#> ==============================================================
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of mu while keeping sigma constant
#> ---------------------------------------------------------------------------
#>  It. 1:    Global deviance: 4527.19 | Deviance change: 0.60
#>  It. 2:    Global deviance: 4527.20 | Deviance change: 0.00
#>  Mu converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for mu by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.30...
#>  => Optimal lambda: 0.26 | GAIC = 513.77 
#>  Updating beta and mu...
#>  Global deviance: 4526.74 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of sigma while keeping mu constant
#> ---------------------------------------------------------------------------
#>  It. 1:    Global deviance: 4526.70 | Deviance change: -0.04
#>  Sigma converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for sigma by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 500.00...
#>  => Optimal lambda: 500.00 | GAIC = 511.94 
#>  Updating gamma and sigma...
#>  Global deviance: 4526.70 
#> 
#> ---------------------------------------------------------------------------
#> Finished outer it. 2 
#> Global deviance = 4526.70 | Deviance change: 0.10 | Model not converged!
#> ---------------------------------------------------------------------------
#> 
#> 
#> ==============================================================
#>           Starting outer optimization - Iteration 3 
#> ==============================================================
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of mu while keeping sigma constant
#> ---------------------------------------------------------------------------
#>  It. 1:    Global deviance: 4526.71 | Deviance change: 0.01
#>  Mu converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for mu by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.26...
#>  => Optimal lambda: 0.26 | GAIC = 514.22 
#>  Updating beta and mu...
#>  Global deviance: 4526.68 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of sigma while keeping mu constant
#> ---------------------------------------------------------------------------
#>  It. 1:    Global deviance: 4526.67 | Deviance change: -0.01
#>  Sigma converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for sigma by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 500.00...
#>  => Optimal lambda: 500.00 | GAIC = 511.96 
#>  Updating gamma and sigma...
#>  Global deviance: 4526.67 
#> 
#> ---------------------------------------------------------------------------
#> Finished outer it. 3 
#> Global deviance = 4526.67 | Deviance change: -0.02
#> Model converged!
#> Optimization algorithm finished after 3 outer iterations. 
#> Final global deviance: 4526.6735 
#> ========================================================================
#> Time elapsed: [1.17s]

summary(modelP)
#> ==================================================================
#> ---------------   asp23pSpline Estimation Output   ---------------
#> ==================================================================
#> 
#> Estimation type: 'P-Spline' | Family: 'Normal' | Method: 'ML'
#> 
#> == Basis:
#> Knots: 30 (equidistant)
#> Degree: 3 | Basis functions: 32
#> 
#> == Algorithm:
#> Type: 'Adjusted RS-Algorithm' | Initialization: 'PWLS'
#> Lambda optimization criterion: 'GAIC'
#> Algorithm converged after 3 outer iterations.
#> 
#> == Deviance residuals:
#>       Min.    1st Qu.     Median    3rd Qu.        Max 
#> -87.718764 -13.642869   0.533689  14.082316  74.380514 
#> 
#> == Location coefficients for basis (identity link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1     -3.744    233.443  -0.016   0.9872     
#> B2      0.518     46.776   0.011   0.9912     
#> B3      4.826     27.201   0.177   0.8592     
#> B4      9.428     20.800   0.453   0.6506     
#> B5     14.350     23.406   0.613   0.5401     
#> B6     19.299     19.464   0.992   0.3219     
#> B7     23.921     18.534   1.291   0.1974     
#> B8     27.912     16.920   1.650   0.0996 . 
#> B9     31.211     17.066   1.829   0.0680 . 
#> B10    33.842     17.915   1.889   0.0595 . 
#> B11    35.837     19.601   1.828   0.0681 . 
#> B12    36.802     18.760   1.962   0.0504 . 
#> B13    36.056     14.290   2.523   0.0119 * 
#> B14    33.179     15.046   2.205   0.0279 * 
#> B15    28.192     15.981   1.764   0.0783 . 
#> B16    21.594     14.043   1.538   0.1248     
#> B17    13.875     12.571   1.104   0.2702     
#> B18     5.553     11.501   0.483   0.6294     
#> B19    -2.455     10.974  -0.224   0.8231     
#> B20    -9.180     10.534  -0.871   0.3839     
#> B21   -13.697     10.396  -1.317   0.1883     
#> B22   -15.535      8.944  -1.737   0.0830 . 
#> B23   -14.593      8.495  -1.718   0.0865 . 
#> B24   -10.838      8.237  -1.316   0.1889     
#> B25    -4.225      7.731  -0.547   0.5849     
#> B26     5.190      8.733   0.594   0.5526     
#> B27    16.842      7.346   2.293   0.0223 * 
#> B28    29.985      6.666   4.498   0.0000 *** 
#> B29    44.717      6.982   6.404   0.0000 *** 
#> B30    60.944      8.725   6.985   0.0000 *** 
#> B31    77.844     16.471   4.726   0.0000 *** 
#> B32    94.801     91.462   1.037   0.3005     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> == Scale coefficients for basis (log link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1      3.332      5.344   0.623   0.5333     
#> B2      3.394      1.052   3.226   0.0013 ** 
#> B3      3.456      0.598   5.775   0.0000 *** 
#> B4      3.510      0.442   7.941   0.0000 *** 
#> B5      3.545      0.481   7.376   0.0000 *** 
#> B6      3.560      0.395   9.019   0.0000 *** 
#> B7      3.560      0.375   9.502   0.0000 *** 
#> B8      3.553      0.344  10.336   0.0000 *** 
#> B9      3.543      0.351  10.101   0.0000 *** 
#> B10     3.524      0.378   9.323   0.0000 *** 
#> B11     3.494      0.428   8.173   0.0000 *** 
#> B12     3.448      0.422   8.178   0.0000 *** 
#> B13     3.393      0.340   9.980   0.0000 *** 
#> B14     3.334      0.377   8.835   0.0000 *** 
#> B15     3.272      0.425   7.702   0.0000 *** 
#> B16     3.209      0.398   8.072   0.0000 *** 
#> B17     3.144      0.384   8.185   0.0000 *** 
#> B18     3.075      0.380   8.103   0.0000 *** 
#> B19     3.009      0.382   7.878   0.0000 *** 
#> B20     2.944      0.395   7.447   0.0000 *** 
#> B21     2.872      0.417   6.888   0.0000 *** 
#> B22     2.796      0.380   7.356   0.0000 *** 
#> B23     2.732      0.390   6.999   0.0000 *** 
#> B24     2.688      0.392   6.852   0.0000 *** 
#> B25     2.661      0.380   6.997   0.0000 *** 
#> B26     2.642      0.440   6.005   0.0000 *** 
#> B27     2.619      0.379   6.902   0.0000 *** 
#> B28     2.590      0.354   7.306   0.0000 *** 
#> B29     2.552      0.384   6.637   0.0000 *** 
#> B30     2.509      0.494   5.077   0.0000 *** 
#> B31     2.467      0.956   2.581   0.0101 * 
#> B32     2.425      5.385   0.450   0.6527     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> ------------------------------------------------------------------
#> == Penalization parameters:
#> Location:      0.26 
#> Scale   :    500.00 
#> Order of penalty matrix: 2 
#> 
#> NOTE: With P-Splines additive smoothing terms are added.
#> 1) Std. error for smoothers are only for the linear effect.
#> 2) Std. error for linear terms may be inaccurate.
#> ------------------------------------------------------------------
#> 
#> Number of observations               :     500 
#> Effective degrees of freedom for fit :    7.20 
#> Effective residual degrees of freedom:  492.80 
#> 
#> Log-likelihood :  -2263.34 
#> Global deviance:   4526.67 
#> AIC            :   4541.08 
#> SBC            :   4571.45 
#> ==================================================================
```

The P-Spline optimization algorithm can be traced if `trace` is set to
`TRUE`. A detailed explanation of our implementation of the *iteratively
reweighted least squares* or *RS-algorithm* execute `?EstimateSplines`
and read the paper we provide together with this package.

#### 4.2. Extracting P-Spline Components

Let’s extract components of interest for the P-Spline as with the
B-Spline estimation output (weights, predictions for location and scale
parameters, and the weighted basis matrix):

``` r
betas <- coef(modelP, "location")
P_penweighted_Z_loc <- modelP$weighted_basis$location
P_mu_hat <- fitted(modelP, "location")
P_sigma_hat <- fitted(modelP, "scale")

print(betas[1:5])
#> [1] -3.7436490  0.5181211  4.8263286  9.4279491 14.3503273
print(P_penweighted_Z_loc[1:10, 1:5])
#>               B1        B2        B3           B4 B5
#>  [1,] -0.6239415 0.3454140 0.8043881 0.000000e+00  0
#>  [2,] -0.5539391 0.3446456 0.9017460 9.242883e-05  0
#>  [3,] -0.4962490 0.3427189 0.9937961 6.235652e-04  0
#>  [4,] -0.4448083 0.3398326 1.0863428 1.907435e-03  0
#>  [5,] -0.3741538 0.3336847 1.2325781 6.049063e-03  0
#>  [6,] -0.2663016 0.3176891 1.5115833 2.370442e-02  0
#>  [7,] -0.2207670 0.3075186 1.6569872 3.940798e-02  0
#>  [8,] -0.2095976 0.3046035 1.6959267 4.451528e-02  0
#>  [9,] -0.1012730 0.2627034 2.1731413 1.475397e-01  0
#> [10,] -0.0714443 0.2435757 2.3558090 2.138851e-01  0
print(P_mu_hat[1:5])
#> [1] 0.5258606 0.6925449 0.8408895 0.9832745 1.1981580
print(P_sigma_hat[1:5])
#> [1] 29.78337 29.85561 29.91999 29.98185 30.07530
```

#### 4.3. Visualizing Penalized Basis Functions

You can not only plot the regular untransformed basis functions but also
the weighted and weighted penalized versions of them. We visualize the
penalized weighted basis functions for the linear predictor of
$mathbf{\mathbf{\mu}$}:

``` r
PlotBasisCurves(P_penweighted_Z_loc)
```

<img src="man/figures/README-Visualize_P_penw_Z-1.png" width="90%" height="90%" />

#### 4.4. Visualizing P-Spline

Visualize the P-Spline with confidence intervals:

``` r
plotP <-   
  PlotSplines(model1 = modelP,
              CI = TRUE, 
              level = 0.95, 
              legend = TRUE)
plotP
```

<img src="man/figures/README-plotP-1.png" width="90%" height="90%" />

#### 4.5 Generic R functions for estimation outputs

On our estimation outputs of class `SplineEstimation` generic functions
like `AIC`, `logLik`, `coef`, `deviance`, `residuals`, `fitted`,
`predict`, and `summary` can be applied. See examples:

``` r
print(AIC(modelB))
#> [1] 4609.838
print(AIC(modelP))
#> [1] 4541.082
print(residuals(modelP)[1:5])
#>         1         2         3         4         5 
#> 21.509615 43.276279 13.885790 -3.763643 -9.521720
print(predict(modelB, newdata = c(1, 5, 10, 20), "scale"))
#> [1] 20.57144 25.55446 30.85739 15.71513
print(predict(modelP, newdata = c(1, 5, 10, 20), "location"))
#> [1]  5.211035 26.811247 34.345701 -1.973777
```

Due to overfitting, the AIC of the B-Spline estimation might be slightly
higher. However, the fitted values for location and scale are not very
smooth and thus bad for performing predictions. Further, this means that
B-Spline results are less generalizable.

### 5. Graphical comparison of B- and P-Splines as well as the DGP

Finally, let’s compare estimated location and scale of B- and P-Splines:

``` r
PlotSplines(model1 = modelB,
            model2 = modelP, 
            CI = TRUE, level = 0.95, 
            legend = TRUE,
            show_DGP = FALSE,
            show_data = TRUE) 
```

<img src="man/figures/README-VisCompareBP-1.png" width="90%" height="90%" />

Since our data is generated from the `GenerateData()` function, we know
the underlying data generating process of our Splines. You can easily
compare the estimated P-Spline’s location and scale with the function
values and tolerance interval of the underlying DGP:

``` r
PlotSplines(model1 = modelP, 
            CI = TRUE, level = 0.95, 
            legend = TRUE,
            show_DGP = TRUE,
            show_data = TRUE) 
```

<img src="man/figures/README-VisComparePDGP-1.png" width="90%" height="90%" />

What a fantastic fit!

# Final word

We hope you can solve some of your statistical data analysis problems
and programming tasks with the help of our package. Have fun playing
around with its functionalities!

Laura Böhme, Leon Löppert
