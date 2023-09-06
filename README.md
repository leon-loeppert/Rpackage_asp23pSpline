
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
via `GenerateBasis()`.

The main function of our package `EstimateSplines()` integrates these
calculations and allows the user to fit a B-Spline or P-Spline model for
the data provided. The optimization algorithm in the B-Spline fitting
implements the *Fisher-Scoring algorithm* from *Hannes Riebl’s*
(<hriebl@uni-goettingen.de>) *lmls*-package (see [Riebl, H.,
2022](https://cran.r-project.org/web/packages/lmls/vignettes/lmls.pdf)).
Our P-Spline optimization algorithm is an adapted version of the so
called *RS-algorithm* by [Stasinopoulos et
al. (2017)](https://doi.org/10.1201/b21973). Basically, this is an
*iteratively reweighted least squares algorithm*, where the vector of
$\mathbf{\mu}$ and $\mathbf{\sigma}$ are alternately optimized while the
other parameter is held constant, respectively. After each of these so
called *inner iterations* an additional optimization of the penalty
parameter $\lambda$ based on the target function for *GCV* or *GAIC* is
performed. The maximum-likelihood optimization stops when the outer
global deviance, based on the log-likelihood for the normal
distribution, converges. The model outputs are of class
`SplineEstimation` and not only list fitted values for location and
scale but also other desired metrics like the weights in the linear
predictor based on weighted basis matrices, goodness of fit measures,
degrees of freedom, variance-covariance matrices, residuals and many
more.

We round off our package with functions based on the `ggplot2` library
that allow plotting the results of the functions above. The function
`PlotBasisCurves()` lets the user plot original, weighted and penalized
basis matrices. With `PlotSplines()` we integrate a generic plotting
function for B- and P-Splines, the data as well as its underlying data
generating process.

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

print(Z[1:10, 1:10])
#>               B1        B2        B3           B4 B5 B6 B7 B8 B9 B10
#>  [1,] 0.16666667 0.6666667 0.1666667 0.000000e+00  0  0  0  0  0   0
#>  [2,] 0.14796770 0.6651836 0.1868389 9.803705e-06  0  0  0  0  0   0
#>  [3,] 0.13255757 0.6614649 0.2059114 6.614007e-05  0  0  0  0  0   0
#>  [4,] 0.11881676 0.6558941 0.2250868 2.023171e-04  0  0  0  0  0   0
#>  [5,] 0.09994362 0.6440285 0.2553863 6.416096e-04  0  0  0  0  0   0
#>  [6,] 0.07113424 0.6131562 0.3131953 2.514271e-03  0  0  0  0  0   0
#>  [7,] 0.05897107 0.5935265 0.3433225 4.179910e-03  0  0  0  0  0   0
#>  [8,] 0.05598750 0.5879002 0.3513906 4.721630e-03  0  0  0  0  0   0
#>  [9,] 0.02705195 0.5070309 0.4502680 1.564918e-02  0  0  0  0  0   0
#> [10,] 0.01908414 0.4701134 0.4881162 2.268628e-02  0  0  0  0  0   0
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
    knots = m, 
    degree = l,
    quantile_based = FALSE,
    spline_type = "B",
    trace = FALSE
    )

summary(modelB)
#> ==================================================================
#> ---------------   asp23pSpline Estimation Output   ---------------
#> ==================================================================
#> 
#> Estimation type: 'B-Spline' | Family: 'Normal' | Method: 'ML'
#> 
#> == Basis:
#> Degree: 3 | Knots: 30 (equidistant) | Basis functions: 32
#> 
#> == Algorithm:
#> Type: 'lmls-Package' | Iterations: 13 
#> 
#> == Deviance residuals:
#>       Min.    1st Qu.     Median    3rd Qu.        Max 
#>   -81.2093   -14.1075    -0.6809    13.4220    81.2523 
#> 
#> == Location coefficients for basis (identity link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1    -71.042    203.129  -0.350   0.7267     
#> B2     36.043     37.512   0.961   0.3372     
#> B3    -18.202     22.677  -0.803   0.4226     
#> B4     -0.512     24.522  -0.021   0.9834     
#> B5     30.526     21.074   1.448   0.1482     
#> B6      6.389     19.899   0.321   0.7483     
#> B7     40.687     16.936   2.402   0.0167 * 
#> B8     18.318     14.301   1.281   0.2009     
#> B9     42.701     17.742   2.407   0.0165 * 
#> B10    12.039     17.106   0.704   0.4819     
#> B11    37.429     21.537   1.738   0.0829 . 
#> B12    46.970     17.055   2.754   0.0061 ** 
#> B13    30.107     13.045   2.308   0.0215 * 
#> B14    52.127     15.294   3.408   0.0007 *** 
#> B15    16.127     14.451   1.116   0.2651     
#> B16    23.901     14.433   1.656   0.0985 . 
#> B17    24.361     12.950   1.881   0.0606 . 
#> B18    -1.478     10.362  -0.143   0.8867     
#> B19     4.479      9.946   0.450   0.6527     
#> B20   -17.523     11.270  -1.555   0.1207     
#> B21   -16.345     11.265  -1.451   0.1475     
#> B22   -14.388      7.551  -1.906   0.0574 . 
#> B23   -14.234      7.483  -1.902   0.0578 . 
#> B24   -10.681      6.903  -1.547   0.1225     
#> B25    -5.488      7.542  -0.728   0.4672     
#> B26    -0.862     10.019  -0.086   0.9315     
#> B27    26.868      7.111   3.778   0.0002 *** 
#> B28    25.296      7.130   3.548   0.0004 *** 
#> B29    43.184      6.677   6.468   0.0000 *** 
#> B30    60.446      8.248   7.329   0.0000 *** 
#> B31    83.335     15.510   5.373   0.0000 *** 
#> B32    96.100     94.972   1.012   0.3122     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> == Scale coefficients for basis (log link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1      5.756      5.344   1.077   0.2820     
#> B2      3.155      1.052   2.999   0.0029 ** 
#> B3      2.526      0.598   4.221   0.0000 *** 
#> B4      4.582      0.442  10.366   0.0000 *** 
#> B5      2.862      0.481   5.956   0.0000 *** 
#> B6      3.944      0.395   9.990   0.0000 *** 
#> B7      3.521      0.375   9.397   0.0000 *** 
#> B8      3.002      0.344   8.734   0.0000 *** 
#> B9      3.999      0.351  11.403   0.0000 *** 
#> B10     3.036      0.378   8.031   0.0000 *** 
#> B11     4.162      0.428   9.735   0.0000 *** 
#> B12     2.973      0.422   7.051   0.0000 *** 
#> B13     3.201      0.340   9.415   0.0000 *** 
#> B14     3.676      0.377   9.739   0.0000 *** 
#> B15     2.736      0.425   6.440   0.0000 *** 
#> B16     3.486      0.398   8.769   0.0000 *** 
#> B17     3.251      0.384   8.466   0.0000 *** 
#> B18     2.892      0.380   7.620   0.0000 *** 
#> B19     2.794      0.382   7.313   0.0000 *** 
#> B20     3.041      0.395   7.691   0.0000 *** 
#> B21     3.464      0.417   8.308   0.0000 *** 
#> B22     2.115      0.380   5.563   0.0000 *** 
#> B23     2.852      0.390   7.306   0.0000 *** 
#> B24     2.274      0.392   5.796   0.0000 *** 
#> B25     2.617      0.380   6.881   0.0000 *** 
#> B26     3.186      0.440   7.241   0.0000 *** 
#> B27     2.116      0.379   5.577   0.0000 *** 
#> B28     3.004      0.354   8.474   0.0000 *** 
#> B29     2.304      0.384   5.992   0.0000 *** 
#> B30     2.582      0.494   5.224   0.0000 *** 
#> B31     1.975      0.956   2.067   0.0393 * 
#> B32     5.549      5.385   1.030   0.3034     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Number of obervations      :     500 
#> Degrees of freedom for fit :   64.00 
#> Residual degrees of freedom:  436.00 
#> 
#> Log-likelihood :  -2240.91 
#> Global deviance:   4481.82 
#> AIC            :   4609.82 
#> SBC            :   4488.03 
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
and the fitted values for $\mathbf{\mathbf{\mu}}$, which are the most
interesting components of the B-Spline estimation:

``` r
betas <- modelB$weights$location
B_weighted_Z_loc <- modelB$weighted_basis$location
B_mu_hat <- fitted(modelB)$location

print(betas[1: 10])
#>       Z.B1       Z.B2       Z.B3       Z.B4       Z.B5       Z.B6       Z.B7 
#> -71.041557  36.042703 -18.201520  -0.511800  30.525740   6.389357  40.686547 
#>       Z.B8       Z.B9      Z.B10 
#>  18.318282  42.700931  12.038673
print(B_weighted_Z_loc[1:10, 1:10])
#>               B1       B2        B3            B4 B5 B6 B7 B8 B9 B10
#>  [1,] -11.840260 24.02847 -3.033587  0.000000e+00  0  0  0  0  0   0
#>  [2,] -10.511856 23.97501 -3.400752 -5.017536e-06  0  0  0  0  0   0
#>  [3,]  -9.417096 23.84098 -3.747901 -3.385049e-05  0  0  0  0  0   0
#>  [4,]  -8.440928 23.64020 -4.096922 -1.035459e-04  0  0  0  0  0   0
#>  [5,]  -7.100150 23.21253 -4.648418 -3.283758e-04  0  0  0  0  0   0
#>  [6,]  -5.053487 22.09981 -5.700630 -1.286804e-03  0  0  0  0  0   0
#>  [7,]  -4.189397 21.39230 -6.248991 -2.139278e-03  0  0  0  0  0   0
#>  [8,]  -3.977439 21.18951 -6.395844 -2.416530e-03  0  0  0  0  0   0
#>  [9,]  -1.921813 18.27476 -8.195562 -8.009253e-03  0  0  0  0  0   0
#> [10,]  -1.355767 16.94416 -8.884456 -1.161084e-02  0  0  0  0  0   0
print(B_mu_hat[1:10])
#>         1         2         3         4         5         6         7         8 
#>  9.154623 10.062402 10.675952 11.102245 11.463631 11.344404 10.951773 10.813814 
#>         9        10 
#>  8.149380  6.692325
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
    knots = m,
    degree = l,                      
    quantile_based = FALSE,           
    spline_type = "P",               
    init_method = "lmls",            
    lambda_criterion = "GAIC",       
    trace = TRUE)
#> 
#> Optimization algorithm initialized with lmls results using 32 basis functions of degree 3 based on 30 knots.
#> 
#> ==============================================================
#>           Starting outer optimization - Iteration 1 
#> ==============================================================
#>  Starting global deviance = 4481.82 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of mu while keeping sigma constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4501.40 | Deviance change: 19.58
#>  It. 2: Global deviance: 4501.25 | Deviance change: -0.15
#>  It. 3: Global deviance: 4501.22 | Deviance change: -0.03
#>  Mu converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for mu by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.50...
#>  => Optimal lambda: 0.28 | GAIC = 512.22 
#>  Updating beta and mu...
#>  Global deviance: 4499.03 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of sigma while keeping mu constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4526.11 | Deviance change: 27.08
#>  It. 2: Global deviance: 4524.54 | Deviance change: -1.56
#>  It. 3: Global deviance: 4524.31 | Deviance change: -0.23
#>  It. 4: Global deviance: 4524.23 | Deviance change: -0.08
#>  It. 5: Global deviance: 4524.20 | Deviance change: -0.03
#>  Sigma converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for sigma by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 100.00...
#>  => Optimal lambda: 444.55 | GAIC = 515.39 
#>  Updating gamma and sigma...
#>  Global deviance: 4527.33 
#> 
#> ---------------------------------------------------------------------------
#> Finished outer it. 1 
#> Global deviance = 4527.33 | Deviance change: 45.51 | Model not converged!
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
#>  It. 1: Global deviance: 4526.94 | Deviance change: -0.39
#>  It. 2: Global deviance: 4526.94 | Deviance change: -0.00
#>  Mu converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for mu by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.28...
#>  => Optimal lambda: 0.26 | GAIC = 513.86 
#>  Updating beta and mu...
#>  Global deviance: 4526.61 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of sigma while keeping mu constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4526.50 | Deviance change: -0.11
#>  It. 2: Global deviance: 4526.50 | Deviance change: 0.01
#>  Sigma converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for sigma by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 444.55...
#>  => Optimal lambda: 444.55 | GAIC = 512.26 
#>  Updating gamma and sigma...
#>  Global deviance: 4526.52 
#> 
#> ---------------------------------------------------------------------------
#> Finished outer it. 2 
#> Global deviance = 4526.52 | Deviance change: -0.80 | Model not converged!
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
#>  It. 1: Global deviance: 4526.51 | Deviance change: -0.01
#>  Mu converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for mu by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.26...
#>  => Optimal lambda: 0.25 | GAIC = 514.20 
#>  Updating beta and mu...
#>  Global deviance: 4526.50 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of sigma while keeping mu constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4526.48 | Deviance change: -0.02
#>  Sigma converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for sigma by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 444.55...
#>  => Optimal lambda: 444.56 | GAIC = 512.20 
#>  Updating gamma and sigma...
#>  Global deviance: 4526.48 
#> 
#> ---------------------------------------------------------------------------
#> Finished outer it. 3 
#> Global deviance = 4526.48 | Deviance change: -0.05 | Model not converged!
#> ---------------------------------------------------------------------------
#> 
#> 
#> ==============================================================
#>           Starting outer optimization - Iteration 4 
#> ==============================================================
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of mu while keeping sigma constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4526.45 | Deviance change: -0.02
#>  Mu converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for mu by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.25...
#>  => Optimal lambda: 0.26 | GAIC = 514.22 
#>  Updating beta and mu...
#>  Global deviance: 4526.47 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of sigma while keeping mu constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4526.48 | Deviance change: 0.01
#>  Sigma converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for sigma by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 444.56...
#>  => Optimal lambda: 444.56 | GAIC = 512.25 
#>  Updating gamma and sigma...
#>  Global deviance: 4526.48 
#> 
#> ---------------------------------------------------------------------------
#> Finished outer it. 4 
#> Global deviance = 4526.48 | Deviance change: 0.00
#> Model converged!
#> Optimization algorithm finished after 4 outer iterations.
#> ------------------------------------------------------------------------
#> Time elapsed: [0.93s]

summary(modelP)
#> ==================================================================
#> ---------------   asp23pSpline Estimation Output   ---------------
#> ==================================================================
#> 
#> Estimation type: 'P-Spline' | Family: 'Normal' | Method: 'ML'
#> 
#> == Basis:
#> Degree: 3 | Knots: 30 (equidistant) | Basis functions: 32
#> 
#> == Algorithm:
#> Type: 'Adjusted RS-Algorithm' | Initialization: 'lmls'
#> Lambda optimization criterion: 'GAIC'
#> Algorithm converged after 4 outer iterations.
#> 
#> == Deviance residuals:
#>       Min.    1st Qu.     Median    3rd Qu.        Max 
#> -87.717704 -13.645489   0.535549  14.074655  74.379206 
#> 
#> == Location coefficients for basis (identity link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1     -3.688    232.364  -0.016   0.9873     
#> B2      0.558     46.609   0.012   0.9905     
#> B3      4.850     27.138   0.179   0.8582     
#> B4      9.439     20.791   0.454   0.6500     
#> B5     14.353     23.427   0.613   0.5404     
#> B6     19.296     19.482   0.990   0.3224     
#> B7     23.916     18.542   1.290   0.1977     
#> B8     27.908     16.922   1.649   0.0997 . 
#> B9     31.209     17.069   1.828   0.0681 . 
#> B10    33.842     17.924   1.888   0.0596 . 
#> B11    35.838     19.613   1.827   0.0683 . 
#> B12    36.804     18.769   1.961   0.0505 . 
#> B13    36.057     14.291   2.523   0.0119 * 
#> B14    33.180     15.044   2.206   0.0279 * 
#> B15    28.193     15.978   1.765   0.0783 . 
#> B16    21.595     14.043   1.538   0.1247     
#> B17    13.877     12.574   1.104   0.2703     
#> B18     5.556     11.508   0.483   0.6294     
#> B19    -2.449     10.983  -0.223   0.8236     
#> B20    -9.173     10.543  -0.870   0.3847     
#> B21   -13.691     10.397  -1.317   0.1885     
#> B22   -15.534      8.935  -1.739   0.0827 . 
#> B23   -14.595      8.477  -1.722   0.0857 . 
#> B24   -10.841      8.221  -1.319   0.1879     
#> B25    -4.230      7.725  -0.547   0.5843     
#> B26     5.184      8.740   0.593   0.5533     
#> B27    16.835      7.360   2.287   0.0226 * 
#> B28    29.981      6.683   4.486   0.0000 *** 
#> B29    44.718      7.000   6.389   0.0000 *** 
#> B30    60.955      8.744   6.971   0.0000 *** 
#> B31    77.867     16.505   4.718   0.0000 *** 
#> B32    94.836     91.641   1.035   0.3012     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> == Scale coefficients for basis (log link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1      3.321      5.344   0.621   0.5346     
#> B2      3.387      1.052   3.220   0.0014 ** 
#> B3      3.453      0.598   5.770   0.0000 *** 
#> B4      3.510      0.442   7.942   0.0000 *** 
#> B5      3.546      0.481   7.379   0.0000 *** 
#> B6      3.562      0.395   9.023   0.0000 *** 
#> B7      3.561      0.375   9.503   0.0000 *** 
#> B8      3.552      0.344  10.335   0.0000 *** 
#> B9      3.543      0.351  10.101   0.0000 *** 
#> B10     3.525      0.378   9.325   0.0000 *** 
#> B11     3.495      0.428   8.175   0.0000 *** 
#> B12     3.449      0.422   8.179   0.0000 *** 
#> B13     3.393      0.340   9.980   0.0000 *** 
#> B14     3.334      0.377   8.834   0.0000 *** 
#> B15     3.272      0.425   7.702   0.0000 *** 
#> B16     3.209      0.398   8.072   0.0000 *** 
#> B17     3.144      0.384   8.186   0.0000 *** 
#> B18     3.076      0.380   8.105   0.0000 *** 
#> B19     3.010      0.382   7.880   0.0000 *** 
#> B20     2.946      0.395   7.451   0.0000 *** 
#> B21     2.873      0.417   6.890   0.0000 *** 
#> B22     2.795      0.380   7.352   0.0000 *** 
#> B23     2.729      0.390   6.992   0.0000 *** 
#> B24     2.685      0.392   6.845   0.0000 *** 
#> B25     2.660      0.380   6.995   0.0000 *** 
#> B26     2.643      0.440   6.008   0.0000 *** 
#> B27     2.622      0.379   6.908   0.0000 *** 
#> B28     2.592      0.354   7.314   0.0000 *** 
#> B29     2.554      0.384   6.644   0.0000 *** 
#> B30     2.511      0.494   5.081   0.0000 *** 
#> B31     2.469      0.956   2.583   0.0101 * 
#> B32     2.427      5.385   0.451   0.6525     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> ------------------------------------------------------------------
#> == Penalization parameters:
#> Location:      0.26 
#> Scale   :    444.56 
#> Order of penalty matrix: 2 
#> 
#> NOTE: With P-Splines additive smoothing terms are added.
#> 1) Std. error for smoothers are only for the linear effect.
#> 2) Std. error for linear terms may be inaccurate.
#> ------------------------------------------------------------------
#> 
#> Number of observations               :     500 
#> Effective degrees of freedom for fit :    7.14 
#> Effective residual degrees of freedom:  492.86 
#> 
#> Log-likelihood :  -2263.24 
#> Global deviance:   4526.48 
#> AIC            :   4540.75 
#> SBC            :   4570.83 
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
betas <- modelP$weights$location
P_penweighted_Z_loc <- modelP$weighted_basis$location
P_mu_hat <- fitted(modelP)$location
P_sigma_hat <- fitted(modelP)$scale

print(betas[1: 10])
#>  [1] -3.6879315  0.5576259  4.8501282  9.4390096 14.3526339 19.2960629
#>  [7] 23.9163521 27.9078871 31.2085170 33.8419279
print(P_penweighted_Z_loc[1:10, 1:10])
#>                B1        B2        B3           B4 B5 B6 B7 B8 B9 B10
#>  [1,] -0.61465525 0.3717506 0.8083547 0.000000e+00  0  0  0  0  0   0
#>  [2,] -0.54569473 0.3709236 0.9061927 9.253727e-05  0  0  0  0  0   0
#>  [3,] -0.48886324 0.3688500 0.9986967 6.242968e-04  0  0  0  0  0   0
#>  [4,] -0.43818808 0.3657436 1.0916998 1.909673e-03  0  0  0  0  0   0
#>  [5,] -0.36858522 0.3591270 1.2386562 6.056160e-03  0  0  0  0  0   0
#>  [6,] -0.26233819 0.3419118 1.5190372 2.373222e-02  0  0  0  0  0   0
#>  [7,] -0.21748127 0.3309658 1.6651581 3.945421e-02  0  0  0  0  0   0
#>  [8,] -0.20647807 0.3278284 1.7042896 4.456751e-02  0  0  0  0  0   0
#>  [9,] -0.09976574 0.2827336 2.1838575 1.477128e-01  0  0  0  0  0   0
#> [10,] -0.07038098 0.2621474 2.3674260 2.141360e-01  0  0  0  0  0   0
print(P_mu_hat[1:10])
#>  [1] 0.5654501 0.7315141 0.8793078 1.0211649 1.2352541 1.6223431 1.8180968
#>  [8] 1.8702075 2.5145381 2.7733284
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
like `AIC`, `logLik`, `coef`, `deviance`, `residuals`, `predict`, and
`summary` can be applied. See examples:

``` r
print(AIC(modelB))
#> [1] 4609.818
print(AIC(modelP))
#> [1] 4540.752
print(residuals(modelP)[1:10])
#>          1          2          3          4          5          6          7 
#>  21.470026  43.237310  13.847372  -3.801533  -9.558816 -51.827303  22.600178 
#>          8          9         10 
#>  37.337233  -7.747959   1.672643
print(predict(modelP)$scale[1:10])
#>  [1] 29.57888 29.65525 29.72333 29.78875 29.88759 30.06653 30.15705 30.18114
#>  [9] 30.47863 30.59770
```

Due to overfitting, the AIC of the B-Spline estimation is slightly
higher. However, the fitted values for location and scale are not very
smooth and thus bad for performing predictions. Further, this means that
B-Spline results are less generalizable.

### 5. Graphical comparison of B- and P-Splines as well as the DGP

Finally, let’s compare estimated location and scale of B- and P-Splines:

``` r
PlotSplines(model1 = modelB,
            model2 = modelP, 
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
PlotSplines(model1 = modelB,
            model2 = modelP, 
            CI = TRUE, level = 0.95, legend = TRUE,
            show_B = FALSE, show_P = TRUE,
            show_DGP = TRUE,
            show_data = TRUE) 
```

<img src="man/figures/README-VisComparePDGP-1.png" width="90%" height="90%" />

What a fantastic fit!

# Final word

We hope you can solve some of your statistical problems and programming
tasks with the help of our package. Have fun playing around with its
functionalities!

Laura Böhme, Leon Löppert
