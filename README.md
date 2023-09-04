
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
process not only models varying location (= mean or
$\mathbf{\mathbf{\mu}}$) but also scale (= standard deviation or
$\mathbf{\sigma}$) across the data. The foundation of estimating the
non-linear effect of one covariate on a gaussian response with Splines
is the implementation of basis functions via `GenerateBasis()`.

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
#>  [2,] 0.14717956 0.6650517 0.1877575 1.115414e-05  0  0  0  0  0   0
#>  [3,] 0.14068716 0.6637333 0.1955519 2.760834e-05  0  0  0  0  0   0
#>  [4,] 0.12085899 0.6568712 0.2220951 1.747207e-04  0  0  0  0  0   0
#>  [5,] 0.11739858 0.6551830 0.2271951 2.233073e-04  0  0  0  0  0   0
#>  [6,] 0.11248701 0.6525064 0.2346978 3.088485e-04  0  0  0  0  0   0
#>  [7,] 0.10369324 0.6468262 0.2489585 5.219924e-04  0  0  0  0  0   0
#>  [8,] 0.07681679 0.6207780 0.3004415 1.963776e-03  0  0  0  0  0   0
#>  [9,] 0.04533948 0.5645447 0.3828438 7.272032e-03  0  0  0  0  0   0
#> [10,] 0.03099954 0.5220000 0.4338253 1.317514e-02  0  0  0  0  0   0
```

#### 2.3. Visualizing Basis Functions

You can visualize the untransformed basis functions as follows:

``` r
PlotBasisCurves(Z, legend = FALSE)
```

<img src="man/figures/README-VisualizeBasis-1.png" width="90%" height="90%" />

### 3. B-Splines

#### 3.1. Estimating B-spline

Next, we’ll estimate the B-spline with location and scale components and
get an overview over the estimation output:

``` r
modelB <- 
  EstimateSplines(
    z, y,                   
    knots = m, 
    degree = l,
    quantile_based = FALSE,
    spline_type = "B"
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
#> Type: 'lmls-Package' | Iterations: 8 
#> 
#> == Deviance residuals:
#>       Min.    1st Qu.     Median    3rd Qu.        Max 
#> -92.053894 -12.637902   0.665448  13.191992  76.992441 
#> 
#> == Location coefficients for basis (identity link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1      8.949     72.707   0.123   0.9021     
#> B2      1.510     16.797   0.090   0.9284     
#> B3      5.805      7.436   0.781   0.4354     
#> B4      8.567      8.454   1.013   0.3115     
#> B5      2.863      5.682   0.504   0.6145     
#> B6     12.378      6.006   2.061   0.0399 * 
#> B7      9.737      6.810   1.430   0.1535     
#> B8     20.943      6.476   3.234   0.0013 ** 
#> B9      3.695      6.339   0.583   0.5602     
#> B10    10.082      6.752   1.493   0.1361     
#> B11     3.304      7.209   0.458   0.6470     
#> B12   -14.483     10.128  -1.430   0.1534     
#> B13   -13.242     11.917  -1.111   0.2671     
#> B14   -34.651     12.229  -2.834   0.0048 ** 
#> B15   -26.086     10.509  -2.482   0.0134 * 
#> B16   -54.044      9.337  -5.788   0.0000 *** 
#> B17   -17.565      8.678  -2.024   0.0436 * 
#> B18   -62.276     14.053  -4.432   0.0000 *** 
#> B19   -32.492     13.039  -2.492   0.0131 * 
#> B20   -20.950     13.234  -1.583   0.1141     
#> B21     1.518     16.604   0.091   0.9272     
#> B22    15.834     17.202   0.921   0.3578     
#> B23    30.173     18.581   1.624   0.1051     
#> B24    44.135     15.893   2.777   0.0057 ** 
#> B25    38.066     20.060   1.898   0.0584 . 
#> B26     2.619     16.048   0.163   0.8704     
#> B27    40.815     16.423   2.485   0.0133 * 
#> B28     6.128     19.172   0.320   0.7494     
#> B29    13.201     18.587   0.710   0.4779     
#> B30   -41.799     27.595  -1.515   0.1306     
#> B31   -10.109     68.217  -0.148   0.8823     
#> B32  -395.466    303.345  -1.304   0.1930     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> == Scale coefficients for basis (log link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1    -12.468      5.438  -2.293   0.0223 * 
#> B2      4.934      1.083   4.557   0.0000 *** 
#> B3      1.264      0.536   2.358   0.0188 * 
#> B4      3.217      0.507   6.346   0.0000 *** 
#> B5      1.741      0.403   4.323   0.0000 *** 
#> B6      2.591      0.375   6.913   0.0000 *** 
#> B7      2.757      0.380   7.265   0.0000 *** 
#> B8      2.229      0.387   5.755   0.0000 *** 
#> B9      2.752      0.343   8.020   0.0000 *** 
#> B10     2.450      0.376   6.522   0.0000 *** 
#> B11     2.407      0.357   6.738   0.0000 *** 
#> B12     3.190      0.352   9.074   0.0000 *** 
#> B13     3.183      0.388   8.197   0.0000 *** 
#> B14     2.933      0.424   6.919   0.0000 *** 
#> B15     3.045      0.371   8.211   0.0000 *** 
#> B16     3.010      0.351   8.583   0.0000 *** 
#> B17     2.342      0.330   7.088   0.0000 *** 
#> B18     3.857      0.407   9.483   0.0000 *** 
#> B19     2.848      0.393   7.242   0.0000 *** 
#> B20     3.291      0.363   9.078   0.0000 *** 
#> B21     3.591      0.389   9.226   0.0000 *** 
#> B22     3.281      0.436   7.532   0.0000 *** 
#> B23     3.178      0.510   6.232   0.0000 *** 
#> B24     3.193      0.401   7.959   0.0000 *** 
#> B25     3.694      0.442   8.350   0.0000 *** 
#> B26     3.372      0.377   8.940   0.0000 *** 
#> B27     3.206      0.399   8.042   0.0000 *** 
#> B28     3.668      0.427   8.582   0.0000 *** 
#> B29     3.287      0.440   7.478   0.0000 *** 
#> B30     3.200      0.624   5.124   0.0000 *** 
#> B31     5.218      1.188   4.393   0.0000 *** 
#> B32    -4.760      5.678  -0.838   0.4023     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Number of obervations      :     500 
#> Degrees of freedom for fit :   64.00 
#> Residual degrees of freedom:  436.00 
#> 
#> Log-likelihood :  -2191.13 
#> Global deviance:   4382.26 
#> AIC            :   4510.26 
#> SBC            :   4388.47 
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

#### 3.2. Extracting B-spline Components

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
#>      Z.B1      Z.B2      Z.B3      Z.B4      Z.B5      Z.B6      Z.B7      Z.B8 
#>  8.948790  1.510181  5.805199  8.567240  2.863322 12.377535  9.736838 20.942957 
#>      Z.B9     Z.B10 
#>  3.695160 10.082207
print(B_weighted_Z_loc[1:10, 1:10])
#>              B1        B2        B3           B4 B5 B6 B7 B8 B9 B10
#>  [1,] 1.4914650 1.0067876 0.9675332 0.000000e+00  0  0  0  0  0   0
#>  [2,] 1.3170790 1.0043488 1.0899699 9.556016e-05  0  0  0  0  0   0
#>  [3,] 1.2589799 1.0023577 1.1352180 2.365273e-04  0  0  0  0  0   0
#>  [4,] 1.0815417 0.9919947 1.2893062 1.496875e-03  0  0  0  0  0   0
#>  [5,] 1.0505753 0.9894453 1.3189126 1.913127e-03  0  0  0  0  0   0
#>  [6,] 1.0066227 0.9854030 1.3624672 2.645979e-03  0  0  0  0  0   0
#>  [7,] 0.9279291 0.9768250 1.4452538 4.472035e-03  0  0  0  0  0   0
#>  [8,] 0.6874173 0.9374874 1.7441225 1.682414e-02  0  0  0  0  0   0
#>  [9,] 0.4057335 0.8525649 2.2224845 6.230124e-02  0  0  0  0  0   0
#> [10,] 0.2774084 0.7883147 2.5184425 1.128746e-01  0  0  0  0  0   0
print(B_mu_hat[1:10])
#>        1        2        3        4        5        6        7        8 
#> 3.465786 3.411493 3.396792 3.364340 3.360846 3.357139 3.354480 3.385851 
#>        9       10 
#> 3.543084 3.697040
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
procedure until there it is mathematically solveable. You can get the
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

#### 3.3. Visualizing B-splines

You can visualize the B-splines with confidence intervals:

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
P-spline can be better generalised and is therefore not only applicable
to these specific data points.

### 4. P-Splines

#### 4.1. Estimating P-spline

Now, let’s estimate the P-spline with location and scale components and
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
#> ==============================================================
#>           Starting outer optimization - Iteration 1 
#> ==============================================================
#> 
#>  Optimization algorithm initialized with lmls results using 32 basis functions of degree 3 based on 30 knots.
#>  Starting global deviance = 4382.26 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of mu while keeping sigma constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4382.26 | Deviance change: 0.00
#>  Mu converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for mu by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.00...
#>  => Optimal lambda: 0.01 | GAIC = 540.42 
#>  Updating beta and mu...
#>  Global deviance: 4397.59 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of sigma while keeping mu constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4396.91 | Deviance change: -0.68
#>  It. 2: Global deviance: 4396.50 | Deviance change: -0.41
#>  It. 3: Global deviance: 4396.40 | Deviance change: -0.10
#>  It. 4: Global deviance: 4396.38 | Deviance change: -0.01
#>  Sigma converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for sigma by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.00...
#>  => Optimal lambda: 727.35 | GAIC = 530.36 
#>  Updating gamma and sigma...
#>  Global deviance: 4424.40 
#> 
#> ---------------------------------------------------------------------------
#> Finished outer it. 1 
#> Global deviance = 4424.40 | Deviance change: 42.14 | Model not converged!
#> ---------------------------------------------------------------------------
#> 
#> 
#> ==============================================================
#>           Starting outer optimization - Iteration 2 
#> ==============================================================
#> 
#>  Starting global deviance = 4424.40 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of mu while keeping sigma constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4424.32 | Deviance change: -0.08
#>  It. 2: Global deviance: 4424.27 | Deviance change: -0.05
#>  It. 3: Global deviance: 4424.26 | Deviance change: -0.01
#>  Mu converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for mu by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.01...
#>  => Optimal lambda: 0.02 | GAIC = 526.58 
#>  Updating beta and mu...
#>  Global deviance: 4426.14 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of sigma while keeping mu constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4424.64 | Deviance change: -1.50
#>  It. 2: Global deviance: 4424.55 | Deviance change: -0.09
#>  It. 3: Global deviance: 4424.53 | Deviance change: -0.02
#>  Sigma converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for sigma by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 727.35...
#>  => Optimal lambda: 727.35 | GAIC = 511.30 
#>  Updating gamma and sigma...
#>  Global deviance: 4424.46 
#> 
#> ---------------------------------------------------------------------------
#> Finished outer it. 2 
#> Global deviance = 4424.46 | Deviance change: 0.07 | Model not converged!
#> ---------------------------------------------------------------------------
#> 
#> 
#> ==============================================================
#>           Starting outer optimization - Iteration 3 
#> ==============================================================
#> 
#>  Starting global deviance = 4424.46 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of mu while keeping sigma constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4424.79 | Deviance change: 0.33
#>  It. 2: Global deviance: 4424.81 | Deviance change: 0.02
#>  Mu converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for mu by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.02...
#>  => Optimal lambda: 0.02 | GAIC = 524.19 
#>  Updating beta and mu...
#>  Global deviance: 4425.15 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of sigma while keeping mu constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4425.13 | Deviance change: -0.02
#>  Sigma converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for sigma by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 727.35...
#>  => Optimal lambda: 727.35 | GAIC = 511.37 
#>  Updating gamma and sigma...
#>  Global deviance: 4425.13 
#> 
#> ---------------------------------------------------------------------------
#> Finished outer it. 3 
#> Global deviance = 4425.13 | Deviance change: 0.66 | Model not converged!
#> ---------------------------------------------------------------------------
#> 
#> 
#> ==============================================================
#>           Starting outer optimization - Iteration 4 
#> ==============================================================
#> 
#>  Starting global deviance = 4425.13 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of mu while keeping sigma constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4425.15 | Deviance change: 0.02
#>  Mu converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for mu by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.02...
#>  => Optimal lambda: 0.02 | GAIC = 523.84 
#>  Updating beta and mu...
#>  Global deviance: 4425.16 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of sigma while keeping mu constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4425.16 | Deviance change: -0.01
#>  Sigma converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for sigma by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 727.35...
#>  => Optimal lambda: 727.35 | GAIC = 511.37 
#>  Updating gamma and sigma...
#>  Global deviance: 4425.16 
#> 
#> ---------------------------------------------------------------------------
#> Finished outer it. 4 
#> Global deviance = 4425.16 | Deviance change: 0.03
#> Model converged!
#> Optimization algorithm finished after 4 outer iterations.
#> ------------------------------------------------------------------------
#> Time elapsed: [1.75s]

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
#> -88.785852 -13.253665   0.530511  13.227174  78.035452 
#> 
#> == Location coefficients for basis (identity link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1      4.332     79.686   0.054   0.9567     
#> B2      4.946     15.973   0.310   0.7569     
#> B3      5.299      8.042   0.659   0.5102     
#> B4      4.872      7.800   0.625   0.5325     
#> B5      5.987      6.389   0.937   0.3492     
#> B6      9.615      6.187   1.554   0.1208     
#> B7     13.617      6.577   2.071   0.0389 * 
#> B8     14.173      7.078   2.002   0.0458 * 
#> B9     10.366      6.789   1.527   0.1274     
#> B10     6.140      8.002   0.767   0.4433     
#> B11     0.076      8.281   0.009   0.9927     
#> B12    -8.691      8.883  -0.978   0.3284     
#> B13   -18.595     10.383  -1.791   0.0739 . 
#> B14   -27.736     11.838  -2.343   0.0195 * 
#> B15   -34.759     10.794  -3.220   0.0014 ** 
#> B16   -38.824     10.621  -3.655   0.0003 *** 
#> B17   -39.870     10.473  -3.807   0.0002 *** 
#> B18   -40.077     13.452  -2.979   0.0030 ** 
#> B19   -33.844     13.618  -2.485   0.0133 * 
#> B20   -19.606     13.245  -1.480   0.1394     
#> B21    -1.525     14.997  -0.102   0.9191     
#> B22    15.511     17.261   0.899   0.3693     
#> B23    27.850     20.768   1.341   0.1805     
#> B24    33.439     16.891   1.980   0.0483 * 
#> B25    31.999     19.071   1.678   0.0940 . 
#> B26    27.241     16.580   1.643   0.1010     
#> B27    21.774     17.907   1.216   0.2246     
#> B28    12.129     19.788   0.613   0.5402     
#> B29    -3.829     21.402  -0.179   0.8581     
#> B30   -25.566     31.454  -0.813   0.4167     
#> B31   -50.518     61.793  -0.818   0.4140     
#> B32   -75.983    299.454  -0.254   0.7998     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> == Scale coefficients for basis (log link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1      2.298      5.438   0.422   0.6729     
#> B2      2.322      1.083   2.145   0.0324 * 
#> B3      2.347      0.536   4.378   0.0000 *** 
#> B4      2.374      0.507   4.684   0.0000 *** 
#> B5      2.407      0.403   5.975   0.0000 *** 
#> B6      2.450      0.375   6.537   0.0000 *** 
#> B7      2.502      0.380   6.592   0.0000 *** 
#> B8      2.562      0.387   6.613   0.0000 *** 
#> B9      2.631      0.343   7.669   0.0000 *** 
#> B10     2.709      0.376   7.211   0.0000 *** 
#> B11     2.793      0.357   7.817   0.0000 *** 
#> B12     2.874      0.352   8.173   0.0000 *** 
#> B13     2.940      0.388   7.573   0.0000 *** 
#> B14     2.990      0.424   7.054   0.0000 *** 
#> B15     3.028      0.371   8.166   0.0000 *** 
#> B16     3.064      0.351   8.736   0.0000 *** 
#> B17     3.106      0.330   9.402   0.0000 *** 
#> B18     3.157      0.407   7.762   0.0000 *** 
#> B19     3.210      0.393   8.164   0.0000 *** 
#> B20     3.261      0.363   8.996   0.0000 *** 
#> B21     3.306      0.389   8.494   0.0000 *** 
#> B22     3.340      0.436   7.667   0.0000 *** 
#> B23     3.366      0.510   6.602   0.0000 *** 
#> B24     3.389      0.401   8.448   0.0000 *** 
#> B25     3.411      0.442   7.710   0.0000 *** 
#> B26     3.433      0.377   9.101   0.0000 *** 
#> B27     3.459      0.399   8.676   0.0000 *** 
#> B28     3.494      0.427   8.176   0.0000 *** 
#> B29     3.539      0.440   8.050   0.0000 *** 
#> B30     3.592      0.624   5.753   0.0000 *** 
#> B31     3.650      1.188   3.073   0.0022 ** 
#> B32     3.708      5.678   0.653   0.5140     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> ------------------------------------------------------------------
#> == Penalization parameters:
#> Location:      0.02 
#> Scale   :    727.35 
#> Order of penalty matrix: 2 
#> 
#> NOTE: With P-Splines additive smoothing terms are added.
#> 1) Std. error for smoothers are only for the linear effect.
#> 2) Std. error for linear terms may be inaccurate.
#> ------------------------------------------------------------------
#> 
#> Number of observations               :     500 
#> Effective degrees of freedom for fit :   12.01 
#> Effective residual degrees of freedom:  487.99 
#> 
#> Log-likelihood :  -2212.58 
#> Global deviance:   4425.16 
#> AIC            :   4449.18 
#> SBC            :   4499.81 
#> ==================================================================
```

The P-Spline optimization algorithm can be traced if `trace` is set to
`TRUE`. A detailed explanation of our implementation of the *iteratively
reweighted least squares* or *RS-algorithm* execute `?EstimateSplines`
and read the paper we provide together with this package.

#### 4.2. Extracting P-spline Components

Let’s extract components of interest for the P-spline as with the
B-Spline estimation output (weights, predictions for location and scale
parameters, and the weighted basis matrix):

``` r
betas <- modelP$weights$location
P_penweighted_Z_loc <- modelP$weighted_basis$location
P_mu_hat <- fitted(modelP)$location
P_sigma_hat <- fitted(modelP)$scale

print(betas[1: 10])
#>  [1]  4.331975  4.946439  5.299492  4.871846  5.986985  9.614827 13.617095
#>  [8] 14.173467 10.366190  6.139937
print(P_penweighted_Z_loc[1:10, 1:10])
#>              B1       B2        B3           B4 B5 B6 B7 B8 B9 B10
#>  [1,] 0.7219958 3.297626 0.8832486 0.000000e+00  0  0  0  0  0   0
#>  [2,] 0.6375782 3.289638 0.9950195 5.434123e-05  0  0  0  0  0   0
#>  [3,] 0.6094532 3.283116 1.0363259 1.345036e-04  0  0  0  0  0   0
#>  [4,] 0.5235581 3.249173 1.1769911 8.512125e-04  0  0  0  0  0   0
#>  [5,] 0.5085677 3.240823 1.2040184 1.087919e-03  0  0  0  0  0   0
#>  [6,] 0.4872909 3.227583 1.2437788 1.504662e-03  0  0  0  0  0   0
#>  [7,] 0.4491965 3.199486 1.3193536 2.543067e-03  0  0  0  0  0   0
#>  [8,] 0.3327684 3.070640 1.5921870 9.567214e-03  0  0  0  0  0   0
#>  [9,] 0.1964095 2.792486 2.0288775 3.542822e-02  0  0  0  0  0   0
#> [10,] 0.1342892 2.582041 2.2990538 6.418725e-02  0  0  0  0  0   0
print(P_mu_hat[1:10])
#>  [1] 4.902870 4.922290 4.929030 4.950574 4.954497 4.960157 4.970580 5.005163
#>  [9] 5.053201 5.079571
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

#### 4.4. Visualizing P-spline

Visualize the P-spline with confidence intervals:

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
#> [1] 4510.258
print(AIC(modelP))
#> [1] 4449.18
print(residuals(modelP)[1:10])
#>          1          2          3          4          5          6          7 
#>  -4.447092  -2.930031   6.399830  -9.075758  -4.358317  10.823612   6.613467 
#>          8          9         10 
#> -17.735397  -9.821750  30.201259
print(predict(modelP)$scale[1:10])
#>  [1] 10.20037 10.21064 10.21427 10.22609 10.22828 10.23147 10.23743 10.25807
#>  [9] 10.28982 10.30958
```

Due to overfitting, the AIC of the B-Spline estimation is slightly
higher. However, the fitted values for location and scale are not very
smooth and thus bad for performing predictions. Further, this means that
B-Spline results are less generalizable.

### 5. Graphical comparison of B- and P-Splines as well as the DGP

Finally, let’s compare estimated location and scale of B- and P-splines:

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
