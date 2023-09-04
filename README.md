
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
#> -92.055105 -12.638044   0.665111  13.191667  76.990749 
#> 
#> == Location coefficients for basis (identity link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1     -4.063     72.707  -0.056   0.9555     
#> B2    -11.392     16.797  -0.678   0.4980     
#> B3     -7.202      7.436  -0.969   0.3333     
#> B4     -4.824      8.454  -0.571   0.5685     
#> B5    -11.330      5.682  -1.994   0.0468 * 
#> B6     -3.171      6.006  -0.528   0.5978     
#> B7     -7.733      6.810  -1.136   0.2568     
#> B8      1.194      6.476   0.184   0.8538     
#> B9    -18.216      6.339  -2.874   0.0043 ** 
#> B10   -13.168      6.752  -1.950   0.0518 . 
#> B11   -19.654      7.209  -2.726   0.0067 ** 
#> B12   -34.805     10.128  -3.437   0.0006 *** 
#> B13   -28.205     11.917  -2.367   0.0184 * 
#> B14   -41.682     12.229  -3.409   0.0007 *** 
#> B15   -23.419     10.509  -2.228   0.0264 * 
#> B16   -41.361      9.337  -4.430   0.0000 *** 
#> B17     3.525      8.678   0.406   0.6848     
#> B18   -36.467     14.053  -2.595   0.0098 ** 
#> B19    -7.492     13.039  -0.575   0.5659     
#> B20    -3.427     13.234  -0.259   0.7958     
#> B21     4.809     16.604   0.290   0.7722     
#> B22    -0.674     17.202  -0.039   0.9688     
#> B23    -9.258     18.580  -0.498   0.6186     
#> B24   -17.897     15.893  -1.126   0.2607     
#> B25   -42.302     20.060  -2.109   0.0355 * 
#> B26   -88.040     16.048  -5.486   0.0000 *** 
#> B27   -49.197     16.423  -2.996   0.0029 ** 
#> B28   -70.915     19.172  -3.699   0.0002 *** 
#> B29   -39.137     18.587  -2.106   0.0358 * 
#> B30   -60.352     27.595  -2.187   0.0293 * 
#> B31     9.721     68.217   0.143   0.8867     
#> B32  -338.392    303.345  -1.116   0.2652     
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
#> B32    -4.760      5.678  -0.838   0.4022     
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
#>  -4.062959 -11.391999  -7.202395  -4.824232 -11.330152  -3.170678  -7.732655 
#>       Z.B8       Z.B9      Z.B10 
#>   1.193912 -18.215680 -13.167614
print(B_weighted_Z_loc[1:10, 1:10])
#>               B1        B2        B3            B4 B5 B6 B7 B8 B9 B10
#>  [1,] -0.6771599 -7.594666 -1.200399  0.000000e+00  0  0  0  0  0   0
#>  [2,] -0.5979846 -7.576269 -1.352304 -5.381014e-05  0  0  0  0  0   0
#>  [3,] -0.5716062 -7.561249 -1.408442 -1.331890e-04  0  0  0  0  0   0
#>  [4,] -0.4910451 -7.483076 -1.599617 -8.428934e-04  0  0  0  0  0   0
#>  [5,] -0.4769856 -7.463845 -1.636349 -1.077286e-03  0  0  0  0  0   0
#>  [6,] -0.4570301 -7.433352 -1.690386 -1.489957e-03  0  0  0  0  0   0
#>  [7,] -0.4213014 -7.368644 -1.793098 -2.518212e-03  0  0  0  0  0   0
#>  [8,] -0.3121035 -7.071902 -2.163898 -9.473711e-03  0  0  0  0  0   0
#>  [9,] -0.1842124 -6.431293 -2.757392 -3.508197e-02  0  0  0  0  0   0
#> [10,] -0.1259499 -5.946623 -3.124581 -6.355993e-02  0  0  0  0  0   0
print(B_mu_hat[1:10])
#>         1         2         3         4         5         6         7         8 
#> -9.472225 -9.526611 -9.541431 -9.574581 -9.578256 -9.582258 -9.585561 -9.557377 
#>         9        10 
#> -9.407979 -9.260715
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
#>  => Optimal lambda: 0.02 | GAIC = 539.90 
#>  Updating beta and mu...
#>  Global deviance: 4397.64 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of sigma while keeping mu constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4396.98 | Deviance change: -0.66
#>  It. 2: Global deviance: 4396.54 | Deviance change: -0.44
#>  It. 3: Global deviance: 4396.49 | Deviance change: -0.06
#>  It. 4: Global deviance: 4396.48 | Deviance change: -0.01
#>  Sigma converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for sigma by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.00...
#>  => Optimal lambda: 783.81 | GAIC = 530.33 
#>  Updating gamma and sigma...
#>  Global deviance: 4425.24 
#> 
#> ---------------------------------------------------------------------------
#> Finished outer it. 1 
#> Global deviance = 4425.24 | Deviance change: 42.98 | Model not converged!
#> ---------------------------------------------------------------------------
#> 
#> 
#> ==============================================================
#>           Starting outer optimization - Iteration 2 
#> ==============================================================
#> 
#>  Starting global deviance = 4425.24 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of mu while keeping sigma constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4424.92 | Deviance change: -0.32
#>  It. 2: Global deviance: 4424.83 | Deviance change: -0.09
#>  It. 3: Global deviance: 4424.81 | Deviance change: -0.02
#>  Mu converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for mu by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.02...
#>  => Optimal lambda: 0.02 | GAIC = 526.03 
#>  Updating beta and mu...
#>  Global deviance: 4425.77 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of sigma while keeping mu constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4424.22 | Deviance change: -1.55
#>  It. 2: Global deviance: 4424.13 | Deviance change: -0.08
#>  It. 3: Global deviance: 4424.11 | Deviance change: -0.02
#>  Sigma converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for sigma by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 783.81...
#>  => Optimal lambda: 783.81 | GAIC = 511.12 
#>  Updating gamma and sigma...
#>  Global deviance: 4424.05 
#> 
#> ---------------------------------------------------------------------------
#> Finished outer it. 2 
#> Global deviance = 4424.05 | Deviance change: -1.18 | Model not converged!
#> ---------------------------------------------------------------------------
#> 
#> 
#> ==============================================================
#>           Starting outer optimization - Iteration 3 
#> ==============================================================
#> 
#>  Starting global deviance = 4424.05 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of mu while keeping sigma constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4424.27 | Deviance change: 0.22
#>  It. 2: Global deviance: 4424.27 | Deviance change: 0.00
#>  Mu converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for mu by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.02...
#>  => Optimal lambda: 0.02 | GAIC = 524.53 
#>  Updating beta and mu...
#>  Global deviance: 4424.24 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of sigma while keeping mu constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4424.23 | Deviance change: -0.01
#>  Sigma converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for sigma by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 783.81...
#>  => Optimal lambda: 783.81 | GAIC = 511.18 
#>  Updating gamma and sigma...
#>  Global deviance: 4424.23 
#> 
#> ---------------------------------------------------------------------------
#> Finished outer it. 3 
#> Global deviance = 4424.23 | Deviance change: 0.18 | Model not converged!
#> ---------------------------------------------------------------------------
#> 
#> 
#> ==============================================================
#>           Starting outer optimization - Iteration 4 
#> ==============================================================
#> 
#>  Starting global deviance = 4424.23 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of mu while keeping sigma constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4424.24 | Deviance change: 0.01
#>  Mu converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for mu by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.02...
#>  => Optimal lambda: 0.02 | GAIC = 524.57 
#>  Updating beta and mu...
#>  Global deviance: 4424.24 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of sigma while keeping mu constant
#> ---------------------------------------------------------------------------
#>  It. 1: Global deviance: 4424.24 | Deviance change: -0.00
#>  Sigma converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for sigma by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 783.81...
#>  => Optimal lambda: 783.81 | GAIC = 511.18 
#>  Updating gamma and sigma...
#>  Global deviance: 4424.24 
#> 
#> ---------------------------------------------------------------------------
#> Finished outer it. 4 
#> Global deviance = 4424.24 | Deviance change: 0.01
#> Model converged!
#> Optimization algorithm finished after 4 outer iterations.
#> ------------------------------------------------------------------------
#> Time elapsed: [3.23s]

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
#> -81.334423 -13.404542   0.601371  12.976938  81.050730 
#> 
#> == Location coefficients for basis (identity link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1     -8.541     79.548  -0.107   0.9145     
#> B2     -7.931     15.950  -0.497   0.6192     
#> B3     -7.656      8.036  -0.953   0.3412     
#> B4     -8.556      7.800  -1.097   0.2732     
#> B5     -8.309      6.393  -1.300   0.1943     
#> B6     -5.997      6.192  -0.968   0.3333     
#> B7     -3.799      6.584  -0.577   0.5642     
#> B8     -5.525      7.086  -0.780   0.4360     
#> B9    -11.675      6.794  -1.719   0.0863 . 
#> B10   -17.092      8.003  -2.136   0.0332 * 
#> B11   -22.691      8.275  -2.742   0.0063 ** 
#> B12   -28.790      8.870  -3.246   0.0013 ** 
#> B13   -33.334     10.365  -3.216   0.0014 ** 
#> B14   -34.542     11.821  -2.922   0.0036 ** 
#> B15   -31.909     10.784  -2.959   0.0032 ** 
#> B16   -26.000     10.617  -2.449   0.0147 * 
#> B17   -18.728     10.470  -1.789   0.0743 . 
#> B18   -14.936     13.446  -1.111   0.2672     
#> B19   -10.068     13.609  -0.740   0.4598     
#> B20    -3.352     13.237  -0.253   0.8002     
#> B21     0.735     14.996   0.049   0.9609     
#> B22    -1.653     17.270  -0.096   0.9238     
#> B23   -11.753     20.796  -0.565   0.5722     
#> B24   -28.249     16.928  -1.669   0.0958 . 
#> B25   -47.628     19.111  -2.492   0.0130 * 
#> B26   -61.971     16.603  -3.733   0.0002 *** 
#> B27   -65.486     17.907  -3.657   0.0003 *** 
#> B28   -61.542     19.735  -3.118   0.0019 ** 
#> B29   -54.447     21.236  -2.564   0.0106 * 
#> B30   -47.212     31.094  -1.518   0.1296     
#> B31   -40.906     60.857  -0.672   0.5018     
#> B32   -34.881    294.439  -0.118   0.9057     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> == Scale coefficients for basis (log link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1      2.294      5.438   0.422   0.6733     
#> B2      2.320      1.083   2.143   0.0326 * 
#> B3      2.346      0.536   4.376   0.0000 *** 
#> B4      2.374      0.507   4.683   0.0000 *** 
#> B5      2.408      0.403   5.977   0.0000 *** 
#> B6      2.451      0.375   6.540   0.0000 *** 
#> B7      2.503      0.380   6.595   0.0000 *** 
#> B8      2.563      0.387   6.616   0.0000 *** 
#> B9      2.632      0.343   7.672   0.0000 *** 
#> B10     2.710      0.376   7.212   0.0000 *** 
#> B11     2.792      0.357   7.815   0.0000 *** 
#> B12     2.872      0.352   8.168   0.0000 *** 
#> B13     2.938      0.388   7.568   0.0000 *** 
#> B14     2.988      0.424   7.050   0.0000 *** 
#> B15     3.027      0.371   8.164   0.0000 *** 
#> B16     3.064      0.351   8.736   0.0000 *** 
#> B17     3.106      0.330   9.402   0.0000 *** 
#> B18     3.157      0.407   7.761   0.0000 *** 
#> B19     3.210      0.393   8.161   0.0000 *** 
#> B20     3.260      0.363   8.994   0.0000 *** 
#> B21     3.306      0.389   8.493   0.0000 *** 
#> B22     3.341      0.436   7.668   0.0000 *** 
#> B23     3.368      0.510   6.605   0.0000 *** 
#> B24     3.392      0.401   8.454   0.0000 *** 
#> B25     3.414      0.442   7.717   0.0000 *** 
#> B26     3.435      0.377   9.107   0.0000 *** 
#> B27     3.459      0.399   8.676   0.0000 *** 
#> B28     3.491      0.427   8.169   0.0000 *** 
#> B29     3.531      0.440   8.032   0.0000 *** 
#> B30     3.579      0.624   5.731   0.0000 *** 
#> B31     3.630      1.188   3.056   0.0024 ** 
#> B32     3.681      5.678   0.648   0.5171     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> ------------------------------------------------------------------
#> == Penalization parameters:
#> Location:      0.02 
#> Scale   :    783.81 
#> Order of penalty matrix: 2 
#> 
#> NOTE: With P-Splines additive smoothing terms are added.
#> 1) Std. error for smoothers are only for the linear effect.
#> 2) Std. error for linear terms may be inaccurate.
#> ------------------------------------------------------------------
#> 
#> Number of observations               :     500 
#> Effective degrees of freedom for fit :   12.41 
#> Effective residual degrees of freedom:  487.59 
#> 
#> Log-likelihood :  -2212.12 
#> Global deviance:   4424.24 
#> AIC            :   4449.05 
#> SBC            :   4501.34 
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
#>  [1]  -8.540616  -7.931427  -7.656448  -8.555683  -8.309125  -5.996959
#>  [7]  -3.799254  -5.524698 -11.675397 -17.091761
print(P_penweighted_Z_loc[1:10, 1:10])
#>               B1        B2        B3            B4 B5 B6 B7 B8 B9 B10
#>  [1,] -1.4234360 -5.287618 -1.276075  0.000000e+00  0  0  0  0  0   0
#>  [2,] -1.2570042 -5.274810 -1.437556 -9.543125e-05  0  0  0  0  0   0
#>  [3,] -1.2015551 -5.264352 -1.497233 -2.362082e-04  0  0  0  0  0   0
#>  [4,] -1.0322102 -5.209926 -1.700460 -1.494855e-03  0  0  0  0  0   0
#>  [5,] -1.0026562 -5.196537 -1.739507 -1.910546e-03  0  0  0  0  0   0
#>  [6,] -0.9607084 -5.175307 -1.796951 -2.642410e-03  0  0  0  0  0   0
#>  [7,] -0.8856042 -5.130255 -1.906138 -4.466002e-03  0  0  0  0  0   0
#>  [8,] -0.6560627 -4.923655 -2.300314 -1.680144e-02  0  0  0  0  0   0
#>  [9,] -0.3872271 -4.477645 -2.931224 -6.221720e-02  0  0  0  0  0   0
#> [10,] -0.2647552 -4.140205 -3.321561 -1.127223e-01  0  0  0  0  0   0
print(P_mu_hat[1:10])
#>  [1] -7.987129 -7.969465 -7.963377 -7.944091 -7.940611 -7.935609 -7.926464
#>  [8] -7.896834 -7.858313 -7.839244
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
#> [1] 4510.257
print(AIC(modelP))
#> [1] 4449.05
print(residuals(modelP)[1:10])
#>          1          2          3          4          5          6          7 
#>  -4.495150  -2.976378   6.354029  -9.119972  -4.402268  10.780028   6.570518 
#>          8          9         10 
#> -17.776596  -9.861323  30.162264
print(predict(modelP)$scale[1:10])
#>  [1] 10.17590 10.18663 10.19042 10.20277 10.20506 10.20839 10.21461 10.23618
#>  [9] 10.26936 10.29001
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
