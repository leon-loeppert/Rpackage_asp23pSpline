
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
implements a *Quasi-Newton Scoring algorithm* together with concepts
from *Weighted Least Squares*, *Iteratively Reweighted Least Squares*
(IRLS), and backfitting. It is conceptually build on the algorithm and
derivations of *Hannes Riebl’s* (<hriebl@uni-goettingen.de>)
implementation as part of his *lmls*-package (see [Riebl, H.,
2022](https://cran.r-project.org/web/packages/lmls/vignettes/lmls.pdf))
but integrates elements from the so called *RS-algorithm* by
[Stasinopoulos et al.; 2017](https://doi.org/10.1201/b21973). Our
P-Spline optimization algorithm is is completely based on the
*RS-algorithm* by [Stasinopoulos et al.;
2017](https://doi.org/10.1201/b21973). The vectors $\mathbf{\mu}$ and
$\mathbf{\sigma}$ are alternately optimized using IRLS and backfitting
while the other parameter is held constant, respectively. After each of
these so called *inner iterations* an additional optimization of the
penalty parameter $\lambda$ is performed by minimizing target function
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

x <- data$x 
y <- data$y
```

#### 1.1.2. Data Visualization

We can visualize the generated data using the following plot function:

``` r
PlotSplines(data)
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

- a: left border, default is min(x) (recommended not to change!)
- b: right border, default is max(x) (recommended not to change!)
- m: number of knots
- l: degree of the basis functions

``` r
a <- min(x)
b <- max(x)
m <- 30
l <- 3
```

#### 2.2. Creating Basis Matrix

Now, let’s create the basis matrix using the specified parameters and
equidistant knots:

``` r
Z <- CreateBasis(z = x, a, b, m, l, quantile_based = FALSE)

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
    x, y,    
    penalized = FALSE,
    knots = m, 
    degree = l,
    quantile_based = FALSE,
    init_method = "WLS",
    trace = TRUE
    )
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
#>  Updating gamma and sigma | Global deviance: 4516.53 (-41.78)
#>  Updating beta and mu     | Global deviance: 4516.31 (-0.22)
#> --------------------------------------------------------------
#> Iteration 3:
#>  Updating gamma and sigma | Global deviance: 4498.77 (-17.54)
#>  Updating beta and mu     | Global deviance: 4498.61 (-0.16)
#> --------------------------------------------------------------
#> Iteration 4:
#>  Updating gamma and sigma | Global deviance: 4490.14 (-8.47)
#>  Updating beta and mu     | Global deviance: 4490.07 (-0.07)
#> --------------------------------------------------------------
#> Iteration 5:
#>  Updating gamma and sigma | Global deviance: 4486.04 (-4.03)
#>  Updating beta and mu     | Global deviance: 4486.01 (-0.03)
#> --------------------------------------------------------------
#> Iteration 6:
#>  Updating gamma and sigma | Global deviance: 4484.31 (-1.70)
#>  Updating beta and mu     | Global deviance: 4484.29 (-0.01)
#> --------------------------------------------------------------
#> Iteration 7:
#>  Updating gamma and sigma | Global deviance: 4483.04 (-1.25)
#>  Updating beta and mu     | Global deviance: 4483.03 (-0.02)
#> --------------------------------------------------------------
#> Iteration 8:
#>  Updating gamma and sigma | Global deviance: 4482.27 (-0.76)
#>  Updating beta and mu     | Global deviance: 4482.25 (-0.02)
#> --------------------------------------------------------------
#> Iteration 9:
#>  Updating gamma and sigma | Global deviance: 4481.93 (-0.32)
#>  Updating beta and mu     | Global deviance: 4481.91 (-0.02)
#> --------------------------------------------------------------
#> Iteration 10:
#>  Updating gamma and sigma | Global deviance: 4481.85 (-0.07)
#>  Updating beta and mu     | Global deviance: 4481.84 (-0.01)
#> --------------------------------------------------------------
#> Iteration 11:
#>  Updating gamma and sigma | Global deviance: 4481.83 (-0.01)
#>  Updating beta and mu     | Global deviance: 4481.83 (-0.00)
#> -------------------------------------------------------------- 
#> Model converged after 11 iterations. 
#> Final global deviance: 4481.8259 
#> ==============================================================
#> Time elapsed: [0.32s]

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
#> Algorithm converged after 11 iterations.
#> 
#> == Deviance residuals:
#>       Min.    1st Qu.     Median    3rd Qu.        Max 
#> -81.210703 -14.067299  -0.688052  13.430349  81.270475 
#> 
#> == Location coefficients for basis (identity link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1    -70.135    203.359  -0.345   0.7303     
#> B2     35.775     37.521   0.953   0.3409     
#> B3    -18.000     22.675  -0.794   0.4277     
#> B4     -0.740     24.428  -0.030   0.9758     
#> B5     30.561     20.999   1.455   0.1463     
#> B6      6.492     19.988   0.325   0.7455     
#> B7     40.583     16.946   2.395   0.0171 * 
#> B8     18.369     14.304   1.284   0.1997     
#> B9     42.679     17.737   2.406   0.0165 * 
#> B10    12.039     17.109   0.704   0.4820     
#> B11    37.428     21.540   1.738   0.0830 . 
#> B12    46.971     17.055   2.754   0.0061 ** 
#> B13    30.106     13.045   2.308   0.0215 * 
#> B14    52.128     15.294   3.408   0.0007 *** 
#> B15    16.126     14.451   1.116   0.2651     
#> B16    23.901     14.434   1.656   0.0985 . 
#> B17    24.361     12.950   1.881   0.0606 . 
#> B18    -1.478     10.362  -0.143   0.8867     
#> B19     4.479      9.946   0.450   0.6527     
#> B20   -17.523     11.270  -1.555   0.1207     
#> B21   -16.345     11.265  -1.451   0.1475     
#> B22   -14.389      7.551  -1.906   0.0574 . 
#> B23   -14.234      7.483  -1.902   0.0578 . 
#> B24   -10.682      6.902  -1.548   0.1225     
#> B25    -5.486      7.542  -0.727   0.4674     
#> B26    -0.869     10.019  -0.087   0.9309     
#> B27    26.878      7.112   3.779   0.0002 *** 
#> B28    25.279      7.129   3.546   0.0004 *** 
#> B29    43.216      6.675   6.474   0.0000 *** 
#> B30    60.388      8.231   7.337   0.0000 *** 
#> B31    83.481     15.427   5.412   0.0000 *** 
#> B32    95.127     94.081   1.011   0.3125     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> == Scale coefficients for basis (log link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1      5.802      5.344   1.086   0.2782     
#> B2      3.144      1.052   2.989   0.0029 ** 
#> B3      2.538      0.598   4.241   0.0000 *** 
#> B4      4.573      0.442  10.346   0.0000 *** 
#> B5      2.837      0.481   5.903   0.0000 *** 
#> B6      3.974      0.395  10.067   0.0000 *** 
#> B7      3.515      0.375   9.380   0.0000 *** 
#> B8      3.004      0.344   8.740   0.0000 *** 
#> B9      3.997      0.351  11.396   0.0000 *** 
#> B10     3.037      0.378   8.034   0.0000 *** 
#> B11     4.162      0.428   9.736   0.0000 *** 
#> B12     2.973      0.422   7.050   0.0000 *** 
#> B13     3.201      0.340   9.415   0.0000 *** 
#> B14     3.676      0.377   9.739   0.0000 *** 
#> B15     2.736      0.425   6.440   0.0000 *** 
#> B16     3.486      0.398   8.769   0.0000 *** 
#> B17     3.251      0.384   8.466   0.0000 *** 
#> B18     2.892      0.380   7.620   0.0000 *** 
#> B19     2.793      0.382   7.313   0.0000 *** 
#> B20     3.041      0.395   7.691   0.0000 *** 
#> B21     3.464      0.417   8.308   0.0000 *** 
#> B22     2.115      0.380   5.563   0.0000 *** 
#> B23     2.852      0.390   7.306   0.0000 *** 
#> B24     2.273      0.392   5.796   0.0000 *** 
#> B25     2.617      0.380   6.881   0.0000 *** 
#> B26     3.185      0.440   7.240   0.0000 *** 
#> B27     2.117      0.379   5.579   0.0000 *** 
#> B28     3.003      0.354   8.473   0.0000 *** 
#> B29     2.304      0.384   5.993   0.0000 *** 
#> B30     2.583      0.494   5.226   0.0000 *** 
#> B31     1.950      0.956   2.040   0.0419 * 
#> B32     5.610      5.385   1.042   0.2981     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Number of obervations      :     500 
#> Degrees of freedom for fit :   64.00 
#> Residual degrees of freedom:  436.00 
#> 
#> Log-likelihood :  -2240.91 
#> Global deviance:   4481.83 
#> AIC            :   4609.83 
#> BIC            :   4879.56 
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
#> [1] -70.1346802  35.7746358 -18.0003365  -0.7404529  30.5612699
print(B_weighted_Z_loc[1:10, 1:5])
#>               B1       B2        B3            B4 B5
#>  [1,] -11.689113 23.84976 -3.000056  0.000000e+00  0
#>  [2,] -10.377667 23.79670 -3.363163 -7.259182e-06  0
#>  [3,]  -9.296883 23.66367 -3.706475 -4.897361e-05  0
#>  [4,]  -8.333176 23.46437 -4.051638 -1.498062e-04  0
#>  [5,]  -7.009514 23.03988 -4.597039 -4.750817e-04  0
#>  [6,]  -4.988977 21.93544 -5.637620 -1.861699e-03  0
#>  [7,]  -4.135917 21.23320 -6.179920 -3.095027e-03  0
#>  [8,]  -3.926666 21.03192 -6.325150 -3.496144e-03  0
#>  [9,]  -1.897280 18.13884 -8.104975 -1.158748e-02  0
#> [10,]  -1.338460 16.81814 -8.786255 -1.679812e-02  0
print(B_mu_hat[1:5])
#> [1]  9.13275 10.03705 10.64839 11.07330 11.43386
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
    modelB,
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
    x, y,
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
#>  Starting global deviance = 4543.10 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of mu while keeping sigma constant
#> ---------------------------------------------------------------------------
#>  It. 1:    Global deviance: 4543.10 | Deviance change: 0.00
#>  Mu converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for mu by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.10...
#>  => Optimal lambda: 0.30 | GAIC = 516.93 
#>  Updating beta and mu...
#>  Global deviance: 4545.41 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of sigma while keeping mu constant
#> ---------------------------------------------------------------------------
#>  It. 1:    Global deviance: 4532.42 | Deviance change: -12.98
#>  It. 2:    Global deviance: 4527.70 | Deviance change: -4.72
#>  It. 3:    Global deviance: 4526.75 | Deviance change: -0.96
#>  It. 4:    Global deviance: 4526.41 | Deviance change: -0.34
#>  It. 5:    Global deviance: 4526.27 | Deviance change: -0.14
#>  It. 10:   Global deviance: 4525.72 | Deviance change: -0.09
#>  It. 19:   Global deviance: 4525.18 | Deviance change: -0.04
#>  Sigma converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for sigma by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 200.00...
#>  => Optimal lambda: 1279.39 | GAIC = 512.56 
#>  Updating gamma and sigma...
#>  Global deviance: 4527.75 
#> 
#> ---------------------------------------------------------------------------
#> Finished outer it. 1 
#> Global deviance = 4527.75 | Deviance change: -15.35 | Model not converged!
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
#>  It. 1:    Global deviance: 4528.41 | Deviance change: 0.66
#>  It. 2:    Global deviance: 4528.42 | Deviance change: 0.00
#>  Mu converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for mu by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.30...
#>  => Optimal lambda: 0.26 | GAIC = 513.74 
#>  Updating beta and mu...
#>  Global deviance: 4527.94 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of sigma while keeping mu constant
#> ---------------------------------------------------------------------------
#>  It. 1:    Global deviance: 4527.90 | Deviance change: -0.04
#>  Sigma converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for sigma by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 1279.39...
#>  => Optimal lambda: 1279.39 | GAIC = 509.90 
#>  Updating gamma and sigma...
#>  Global deviance: 4527.90 
#> 
#> ---------------------------------------------------------------------------
#> Finished outer it. 2 
#> Global deviance = 4527.90 | Deviance change: 0.15 | Model not converged!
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
#>  It. 1:    Global deviance: 4527.91 | Deviance change: 0.01
#>  Mu converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for mu by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 0.26...
#>  => Optimal lambda: 0.25 | GAIC = 514.21 
#>  Updating beta and mu...
#>  Global deviance: 4527.88 
#> 
#> ---------------------------------------------------------------------------
#> Starting inner optimization of sigma while keeping mu constant
#> ---------------------------------------------------------------------------
#>  It. 1:    Global deviance: 4527.89 | Deviance change: 0.00
#>  Sigma converged!
#> 
#> ---------------------------------------------------------------------------
#> Finding optimal penalization parameter lambda for sigma by minimizing GAIC 
#> ---------------------------------------------------------------------------
#>  Initializing optimizer with lambda = 1279.39...
#>  => Optimal lambda: 1279.39 | GAIC = 509.93 
#>  Updating gamma and sigma...
#>  Global deviance: 4527.89 
#> 
#> ---------------------------------------------------------------------------
#> Finished outer it. 3 
#> Global deviance = 4527.89 | Deviance change: -0.01
#> Model converged!
#> Optimization algorithm finished after 3 outer iterations. 
#> Final global deviance: 4527.8853 
#> ===========================================================================
#> Time elapsed: [1.38s]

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
#> -87.710639 -13.650527   0.522567  14.127902  74.364666 
#> 
#> == Location coefficients for basis (identity link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1     -4.058    242.402  -0.017   0.9867     
#> B2      0.299     48.210   0.006   0.9951     
#> B3      4.699     27.778   0.169   0.8657     
#> B4      9.373     20.945   0.448   0.6547     
#> B5     14.343     23.273   0.616   0.5380     
#> B6     19.317     19.287   1.002   0.3171     
#> B7     23.945     18.359   1.304   0.1928     
#> B8     27.927     16.770   1.665   0.0965 . 
#> B9     31.211     16.907   1.846   0.0655 . 
#> B10    33.831     17.732   1.908   0.0570 . 
#> B11    35.827     19.417   1.845   0.0656 . 
#> B12    36.805     18.620   1.977   0.0486 * 
#> B13    36.070     14.234   2.534   0.0116 * 
#> B14    33.200     15.024   2.210   0.0276 * 
#> B15    28.214     15.980   1.766   0.0781 . 
#> B16    21.612     14.050   1.538   0.1246     
#> B17    13.889     12.579   1.104   0.2701     
#> B18     5.561     11.513   0.483   0.6293     
#> B19    -2.452     10.989  -0.223   0.8236     
#> B20    -9.178     10.571  -0.868   0.3857     
#> B21   -13.695     10.486  -1.306   0.1922     
#> B22   -15.531      9.074  -1.712   0.0876 . 
#> B23   -14.585      8.667  -1.683   0.0930 . 
#> B24   -10.824      8.389  -1.290   0.1976     
#> B25    -4.207      7.812  -0.539   0.5904     
#> B26     5.209      8.746   0.596   0.5517     
#> B27    16.855      7.310   2.306   0.0215 * 
#> B28    29.984      6.616   4.532   0.0000 *** 
#> B29    44.706      6.939   6.443   0.0000 *** 
#> B30    60.937      8.695   7.008   0.0000 *** 
#> B31    77.848     16.461   4.729   0.0000 *** 
#> B32    94.816     91.571   1.035   0.3010     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> == Scale coefficients for basis (log link):
#>      Estimate Std. Error t-value Pr(>|t|)  
#> B1      3.412      5.344   0.639   0.5234     
#> B2      3.447      1.052   3.277   0.0011 ** 
#> B3      3.482      0.598   5.819   0.0000 *** 
#> B4      3.514      0.442   7.949   0.0000 *** 
#> B5      3.536      0.481   7.357   0.0000 *** 
#> B6      3.548      0.395   8.988   0.0000 *** 
#> B7      3.550      0.375   9.475   0.0000 *** 
#> B8      3.545      0.344  10.313   0.0000 *** 
#> B9      3.533      0.351  10.074   0.0000 *** 
#> B10     3.513      0.378   9.294   0.0000 *** 
#> B11     3.482      0.428   8.146   0.0000 *** 
#> B12     3.440      0.422   8.160   0.0000 *** 
#> B13     3.390      0.340   9.971   0.0000 *** 
#> B14     3.334      0.377   8.834   0.0000 *** 
#> B15     3.273      0.425   7.705   0.0000 *** 
#> B16     3.210      0.398   8.074   0.0000 *** 
#> B17     3.144      0.384   8.187   0.0000 *** 
#> B18     3.076      0.380   8.106   0.0000 *** 
#> B19     3.010      0.382   7.879   0.0000 *** 
#> B20     2.945      0.395   7.448   0.0000 *** 
#> B21     2.879      0.417   6.904   0.0000 *** 
#> B22     2.813      0.380   7.401   0.0000 *** 
#> B23     2.756      0.390   7.061   0.0000 *** 
#> B24     2.709      0.392   6.907   0.0000 *** 
#> B25     2.673      0.380   7.028   0.0000 *** 
#> B26     2.642      0.440   6.005   0.0000 *** 
#> B27     2.611      0.379   6.882   0.0000 *** 
#> B28     2.579      0.354   7.277   0.0000 *** 
#> B29     2.544      0.384   6.618   0.0000 *** 
#> B30     2.507      0.494   5.073   0.0000 *** 
#> B31     2.471      0.956   2.585   0.0100 * 
#> B32     2.434      5.385   0.452   0.6515     
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> ------------------------------------------------------------------
#> == Penalization parameters:
#> Location:      0.25 
#> Scale   :   1279.39 
#> Order of penalty matrix: 2 
#> 
#> NOTE: With P-Splines additive smoothing terms are added.
#> 1) Std. error for smoothers are only for the linear effect.
#> 2) Std. error for linear terms may be inaccurate.
#> ------------------------------------------------------------------
#> 
#> Number of observations               :     500 
#> Effective degrees of freedom for fit :   12.10 
#> Effective residual degrees of freedom:  487.90 
#> 
#> Log-likelihood :  -2263.94 
#> Global deviance:   4527.89 
#> AIC            :   4552.09 
#> BIC            :   4603.08 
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
#> [1] -4.0575585  0.2992106  4.6989947  9.3728911 14.3428901
print(P_penweighted_Z_loc[1:10, 1:5])
#>               B1        B2        B3           B4 B5
#>  [1,] -0.6762597 0.1994738 0.7831658 0.000000e+00  0
#>  [2,] -0.6003876 0.1990300 0.8779551 9.188906e-05  0
#>  [3,] -0.5378601 0.1979173 0.9675766 6.199237e-04  0
#>  [4,] -0.4821060 0.1962505 1.0576816 1.896296e-03  0
#>  [5,] -0.4055271 0.1927002 1.2000588 6.013737e-03  0
#>  [6,] -0.2886313 0.1834629 1.4717029 2.356598e-02  0
#>  [7,] -0.2392786 0.1775895 1.6132706 3.917784e-02  0
#>  [8,] -0.2271726 0.1759060 1.6511827 4.425532e-02  0
#>  [9,] -0.1097649 0.1517090 2.1158069 1.466781e-01  0
#> [10,] -0.0774350 0.1406629 2.2936553 2.126360e-01  0
print(P_mu_hat[1:5])
#> [1] 0.3063798 0.4766894 0.6282538 0.7737224 0.9932456
print(P_sigma_hat[1:5])
#> [1] 31.41451 31.45744 31.49567 31.53236 31.58774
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
  PlotSplines(
    modelP,
    CI = TRUE, 
    level = 0.95, 
    legend = TRUE
    )
plotP
```

<img src="man/figures/README-plotP-1.png" width="90%" height="90%" />

#### 4.5 Generic R functions for estimation outputs

On our estimation outputs of class `SplineEstimation` generic functions
like `AIC`, `BIC`, `logLik`, `coef`, `deviance`, `residuals`, `fitted`,
`predict`, and `summary` can be applied. See examples:

``` r
print(AIC(modelB))
#> [1] 4609.826
print(AIC(modelP))
#> [1] 4552.086
print(residuals(modelP)[1:5])
#>         1         2         3         4         5 
#> 21.729096 43.492135 14.098426 -3.554091 -9.316808
print(predict(modelB, newdata = c(1, 5, 10, 20), "scale"))
#> [1] 20.88473 25.49683 30.85885 15.71611
print(predict(modelP, newdata = c(1, 5, 10, 20), "location"))
#> [1]  5.086590 26.828309 34.363881 -1.955484
```

Due to overfitting, the AIC of the B-Spline estimation might be slightly
higher. However, the fitted values for location and scale are not very
smooth and thus bad for performing predictions. Further, this means that
B-Spline results are less generalizable.

### 5. Graphical comparison of B- and P-Splines as well as the DGP

Finally, let’s compare estimated location and scale of B- and P-Splines:

``` r
PlotSplines(
  modelB,
  modelP, 
  CI = TRUE, level = 0.95, 
  legend = TRUE,
  show_DGP = FALSE,
  show_data = TRUE
  ) 
```

<img src="man/figures/README-VisCompareBP-1.png" width="90%" height="90%" />

Since our data is generated from the `GenerateData()` function, we know
the underlying data generating process of our Splines. You can easily
compare the estimated P-Spline’s location and scale with the function
values and tolerance interval of the underlying DGP:

``` r
PlotSplines(
  modelP, 
  CI = TRUE, level = 0.95, 
  legend = TRUE,
  show_DGP = TRUE,
  show_data = TRUE
  ) 
```

<img src="man/figures/README-VisComparePDGP-1.png" width="90%" height="90%" />

What a fantastic fit!

# Final word

We hope you can solve some of your statistical data analysis problems
and programming tasks with the help of our package. Have fun playing
around with its functionalities!

Laura Böhme, Leon Löppert

     

#### References

Eilers, P. H., & Marx, B. D. (2021). *Practical Smoothing: The Joys of
P-splines*. Cambridge: Cambridge University Press.  
Fahrmeir, L., Kneib, T., Lang, S., & Marx, B. (2013). *Regression:
Models, Methods and Applications*. SpringerLink Bücher. Berlin,
Heidelberg: Springer.  
Riebl, H. (2022). Location-scale regression and the lmls package. URL
<https://cran.r-project.org/web/packages/lmls/vignettes/lmls.pdf>  
Rigby, R. A., & Stasinopoulos, D. M. (2005). Generalized additive models
for location, scale and shape. *Journal of the Royal Statistical
Society: Series C (Applied Statistics)*, 54 (3), 507–554.  
Stasinopoulos, M. D., Rigby, R. A., Heller, G. Z., Voudouris, V., & de
Bastiani, F. (2017). *Flexible Regression and Smoothing: Using GAMLSS in
R*. New York: Chapman and Hall/CRC, 1 ed.
