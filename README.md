# MMVCM: multi-dimensional multi-threshold varying coefficient model

This package is designed to estimate the multi-dimensional multi-threshold varying coefficient model (MMVCM), which can have an unknown number of multi-dimensional jump discontinuities. As a flexible and widely applicable extension of the linear regression model, semi-varying coefficient model has been extensively studied in medical and economic research, usually under the assumption that all coefficient functions are globally continuous. However, plenty of examples in scientific
and business investigations have suggested such an assumption unrealistic.  

We develop a two-stage semi-parametric estimation approach that can perform jump detection and coefficient estimation for the MMVCM model. The total number, locations and sizes of the jumps are determined using one-sided kernels, and the regression coefficients are estimated through the local polynomial method.

## Installation
You can install MMVCM from GitHub using devtools. It should install in 1 minute, but may take longer if you need to update dependencies.  

``` r
library(devtools)
devtools::install_github("chrystal23/MMVCM")
```

## Tutorial

The main function MMVCM requires the following inputs: (The optional input arguments are listed at the bottom of this tutorial)

### Inputs

- `tin` A matrix containing the observed values of the index variables. Each column corresponds to one index variable. **This input argument corresponds to $(\mathbf{T}_1,\ldots, \mathbf{T}_n)^\top$ in our paper.**
- `yin` A vector containing the observed values of the response, **corresponding to $(Y_1,\ldots,Y_n)^\top$ in our paper.**
- `xin` A matrix containing the observed values of the covariates with varying coefficients. Each column corresponds to one covariate. **This input argument corresponds to $({\mathcal{X}}_1,\ldots,{\mathcal{X}}_n)^\top$ in our paper.**
- `zin` A matrix containing the observed values of the covariates with linear (non-varying) coefficients. Each column corresponds to one covariate.  **This input argument corresponds to the notation $(\mathbf{Z}_1,\ldots, \mathbf{Z}_n)^\top$ in our paper.**

The MMVCM function returns a list of estimation results: 

 ### Outputs

- `beta_hat`: A vector of estimated linear coefficients.
- `alp_est`: A list of estimated varying coefficient functions, including detected change point locations (jumptime), estimated jump sizes (jumpsize), and the estimated coefficient function values on the inputs (alp.hat)
- `yhat`: A vector of estimated response given the input.
- `mse`: The mean squared error of response.
- `tuning_parameters`: The tuning parameters selected for our MMVCM method, including h_1, h_tau, h_d, h_2, zeta, and rho_d.

### Examples
An example input data with one index variable can be loaded using
```r
library(MMVCM)
data(syn_data_1d)
```
which include an example response matrix (2000 x 1) `yin`, a linear-coefficient covariate matrix (2000 x 3) `zin`, a varying-coefficient covariate matrix (2000 x 2) `xin`, and an index variable matrix (2000 x 1) `tin`. To implement our MMVCM method on this example data to detect jumps and estimate coefficients, we run
```r
set.seed(123)
res_1d <- MMVCM(tin = tin, yin = yin, xin = xin, zin = zin)
#> Part 1: Estimation of the linear part.
#>   Bandwidth for Part 1: h_1 = 0.0352580660790703
#> Part 2: Estimation of the nonparametric part.
#>   Bandwidths for Part 2: h_tau = 0.0917248910524097; h_d = 0.15724267037556; h_2 = 0.0950007800185672
#>   Threshold: zeta = 0.308069013095616
#>   Searching Stage starts...
#>   Final jump estimates:
#>     alpha_0 dimension 1 at 0.5 with size 0.519969961453578
#>     alpha_1 dimension 1 at 0.197876419378783, 0.5, 0.793958078442265 with size 1.01897988673854, -0.87482433763144, 0.757568336420322
#>     alpha_2 dimension 1 at 0.304027947705157, 0.695972052294843 with size -1.03819768505053, 0.786318699984154
#> MSE: 0.486929719357935
```
Here we leave other arguments as default so the tuning parameters are calculated based on theoretical results or selected through cross validation by default, but users can also specify the tuning parameters via other function arguments if they have any prior knowledge.
The selected tuning parameters and detected jumps can be directly viewed in console outputs. Meanwhile, the complete estimation results, including the estimated jumps and coefficients, are stored in `res_1d`, and can be called using the following code:
```r
j <- l <- 1L
# linear coefficients
res_1d$beta_hat
# jump locations for alpha_j (the coefficient function for the j-th covariate in xin) over the index variable
res_1d$alp_est[[j+1]][[l]]$jumptime
# the corresponding jump sizes
res_1d$alp_est[[j+1]][[l]]$jumpsize
# the estimated coefficient values of alpha_j for the n input data points
res_1d$alp_est[[j+1]]$alp.hat
```
The estimated varying coefficients can be visualized:
```r
pdat_1d = data.frame(t1 = rep(tin[,1], dim(xin)[2]+1),
                     coefficient = do.call(c, lapply(1:(dim(xin)[2]+1), function(j) res_1d$alp_est[[j]]$alp.hat)),
                     term = do.call(c, lapply(1:(dim(xin)[2]+1), function(j) paste0('alpha', rep(j-1, dim(xin)[1])))))
library(ggplot2)
ggplot(pdat_1d, aes(x = t1, y = coefficient)) + geom_point() + facet_wrap(~term)
```
The figure below compares the fitted and true coefficient curves.

<img src="man/figures/alpha_hat_1d.png" width="100%" />

---
The MMVCM function can be similarly applied to an example data with two index variables:
```r
data(syn_data_2d)
set.seed(123)
res_2d <- MMVCM(tin = tin, yin = yin, xin = xin, zin = zin)
#> Part 1: Estimation of the linear part.
#>   Bandwidth for Part 1: h_1 = 0.0705161321581405
#> Part 2: Estimation of the nonparametric part.
#>   Bandwidths for Part 2: h_tau = 0.15724267037556; h_d = 0.314485340751119; h_2 = 0.235864005563339
#>   Threshold: zeta = 0.238900548345357
#>   Searching Stage starts...
#>   Refining Stage starts...
#>   Refining Stage converged in 2 iteration(s).
#>   Final jump estimates:
#>     alpha_0 dimension 1 has no jump.
#>     alpha_1 dimension 1 at 0.287490455632847, 0.602827198887332 with size 1.01877119255928, -1.2118571945587
#>     alpha_2 dimension 1 at 0.493144853407511 with size -1.07423156389534
#>     alpha_0 dimension 2 has no jump.
#>     alpha_1 dimension 2 at 0.513710293184978 with size 0.659296095920349
#>     alpha_2 dimension 2 has no jump.
#> MSE: 0.506224144817577
```
The refinement converges in two iterations. Six local Stage 1 fits had too few neighbors for the constant-coefficient average. The final fit returns predictions for all 2,000 observations.

The estimation results for this example can be also be accessed through:
```r
j <- 1L
l <- 2L
# linear coefficients
res_2d$beta_hat
# jump locations for alpha_j (the coefficient function for the j-th covariate in xin) over t_l (the l-th index dimension)
res_2d$alp_est[[j+1]][[l]]$jumptime
# the corresponding jump sizes
res_2d$alp_est[[j+1]][[l]]$jumpsize
# the estimated coefficient values of alpha_j for the n input data points
res_2d$alp_est[[j+1]]$alp.hat
```
The estimated varying coefficients need to be shown using 3D visualization this time:
```r
pdat_2d = data.frame(t1 = rep(tin[,1], dim(xin)[2]+1),
                     t2 = rep(tin[,2], dim(xin)[2]+1),
                     coefficient = do.call(c, lapply(1:(dim(xin)[2]+1), function(j) res_2d$alp_est[[j]]$alp.hat)),
                     term = do.call(c, lapply(1:(dim(xin)[2]+1), function(j) paste0('alpha', rep(j-1, dim(xin)[1])))))

lattice::cloud(coefficient~t1*t2 | term, data = pdat_2d, 
               pch = 19, cex = 0.3, 
               zlab=list(rot=90), scales = list(arrows=F), 
               par.settings = list(axis.line=list(col="transparent"),
                                   fontsize = list(text = 9))) 
```
The figure below shows the true coefficient surfaces on the left and the estimates on the right.

<img src="man/figures/alpha_hat_2d.png" width="100%" />

### Optional Inputs

When calling the main function MMVCM, users may specify the following optional input argument if needed. However, we recommend doing so only when reliable prior information is available, as the default values are determined based on rigorous theoretical derivations.

- `win` A vector of weights for each observation. If win = NULL (Default), equal weights will be assigned.
- `zeta` The threshold value for change point (jump) detection. If zeta = NULL (Default), the threshold function will be calculated based on theoretical results.
- `bw.seq1` A vector containing the candidate values for bandwidth selection in Part 1 (for h_1). If bw.seq1 = NULL (Default), the candidate values will be generated based on theoretical results.
- `bw.seq2` A vector containing the candidate values for bandwidth selection in Part 2 (for h_tau, h_d, and h_2). If bw.seq2 = NULL (Default), the candidate values will be generated based on theoretical results.
- `kernel` The smoothing kernel used for estimation, including "epan" (Default, the Epanechnikov kernel), "rect", "gauss", "gausvar", and "quar".
- `NbGrid` The number of grid points used for jump detection in each index dimension. Default is 101.
- `nRegGrid` The number of grid points to generate output estimation, mainly for plotting purpose. Default is 101.
- `kFolds` The number of folds for bandwidth cross validation selection. Default is 5.
- `npoly` The polynomial degree argument. The current smoother is local linear.
- `nder` The derivative order for the smoother used to calculate the automatic threshold. Default is 0.
- `hkappa` A numeric value (> 1) for neighborhood width adjustment in jump detection to avoid repeated identification of the same jump. Default is 2.
- `Refine` A boolean indicating whether to perform the Refining Stage (iterative refining) in jump detection.
- `refine_tol` The tolerance value for the Refining Stage. Default is 1e-4.
- `refine_maxiter` The maximum number of iterations allowed in the Refining Stage. Default is 10.
- `verbose` A boolean indicating whether to output more information during function execution. Default is TRUE.
