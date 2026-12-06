#' Multi-dimensional multi-threshold varying coefficient model (MMVCM)
#'
#' Detect discontinuities and estimate coefficients in a semi-varying
#' coefficient model with one or more index variables.
#'
#' @param tin A matrix whose columns contain the index variables.
#' @param yin A numeric response vector or a one-column response matrix.
#' @param xin A matrix whose columns contain covariates with varying coefficients.
#' @param zin A matrix whose columns contain covariates with constant coefficients.
#' @param win Observation weights. The default, `NULL`, gives equal weights.
#' @param zeta A fixed nonnegative jump threshold. With `NULL`, a threshold
#'   is estimated at level 0.05 for each candidate scan bandwidth.
#' @param bw.seq1 Positive candidates for the Stage 1 bandwidth `h_1`.
#'   The default uses a grid scaled by sample size and index dimension.
#' @param bw.seq2 Positive base bandwidths for Stage 2. Candidates for `h_tau`
#'   use these values, and candidates for `h_d` use twice these values.
#'   The default uses a grid scaled by sample size and index dimension.
#' @param kernel Smoothing kernel. One of `"epan"` (the default),
#'   `"rect"`, `"gauss"`, `"gausvar"`, and `"quar"`.
#' @param NbGrid Number of scan points per index dimension.
#' @param nRegGrid Number of output grid points per index dimension.
#' @param kFolds Number of cross-validation folds.
#' @param npoly Local polynomial degree. The default is 1 for local linear smoothing.
#' @param nder Derivative order passed to the smoother used to estimate the
#'   automatic threshold. The default is 0.
#' @param hkappa Factor multiplying `h_tau` to set the minimum separation
#'   between candidate jumps of a coefficient along one index.
#' @param Refine Whether to use iterative refinement for two or more index
#'   variables during cross-validation and the final fit.
#' @param refine_tol Hausdorff distance tolerance for refinement.
#' @param refine_maxiter Maximum number of refinement iterations.
#' @param verbose Whether to report fitting progress.
#'
#' @details Stage 1 selects `h_1` by held-out mean squared error. Stage 2
#'   first scores the scan bandwidth, jump-size bandwidth, and threshold at
#'   `h_2 = sqrt(h_tau * h_d)`. It then tunes `h_2` for the selected triple
#'   using the same folds. The final fit uses the revised jump-size offset
#'   based on the selected `h_1`.
#'
#' @return A list with the following fields:
#'   \describe{
#'     \item{beta_hat}{Estimated constant coefficients.}
#'     \item{alp_est}{Estimated varying coefficients, including jump locations
#'       and sizes for each index and fitted values at the observed inputs.}
#'     \item{yhat}{Fitted responses in the original input order.}
#'     \item{mse}{Mean squared error of the fitted responses.}
#'     \item{tuning_parameters}{Selected `h_1`, `h_tau`, `h_d`, `h_2`,
#'       `zeta`, and `rho_d`. Also available as `tunning_parameters` for
#'       compatibility with earlier versions.}
#'     \item{refinement}{Status and iteration history of the final refinement.}
#'   }
#'
#' @examples
#' data(syn_data_1d)
#' set.seed(123)
#' res_1d <- MMVCM(tin = tin, yin = yin, xin = xin, zin = zin)
#' @md
#' @export
MMVCM <- function(tin, 
                  yin, 
                  xin, 
                  zin, 
                  win = NULL,
                  zeta = NULL,  
                  bw.seq1 = NULL, 
                  bw.seq2 = NULL,
                  kernel= c("epan", "rect", "gauss", "gausvar", "quar"),
                  NbGrid = 101, 
                  nRegGrid = 101,
                  kFolds = 5,
                  npoly = 1, 
                  nder = 0,  
                  hkappa = 2,
                  Refine = TRUE,
                  refine_tol = 1e-4,
                  refine_maxiter = 10,
                  verbose = TRUE){
  
  kernel = match.arg(kernel)
  if (!is.matrix(tin) || !is.matrix(xin) || !is.matrix(zin) ||
      nrow(tin) != nrow(xin) || nrow(tin) != nrow(zin) ||
      length(yin) != nrow(tin) || ncol(tin) < 1L) {
    stop("tin, xin, zin, and yin must have the same number of observations.", call. = FALSE)
  }
  
  n = dim(xin)[1]
  p = dim(xin)[2]
  q = dim(zin)[2]
  m = dim(tin)[2]
  if (length(kFolds) != 1L || !is.finite(kFolds) || kFolds < 2L ||
      kFolds > n || kFolds != floor(kFolds) || n - ceiling(n / kFolds) < 6L) {
    stop("kFolds must give at least two folds and six training observations per fold.",
         call. = FALSE)
  }
  if (length(NbGrid) != 1L || !is.finite(NbGrid) || NbGrid < 2L || NbGrid != floor(NbGrid)) {
    stop("NbGrid must be an integer of at least two.", call. = FALSE)
  }
  if (length(nRegGrid) != 1L || !is.finite(nRegGrid) ||
      nRegGrid < 1L || nRegGrid != floor(nRegGrid)) {
    stop("nRegGrid must be a positive integer.", call. = FALSE)
  }
  
  t_ord = order(tin[,1])
  
  # weight
  win_fit = NULL
  if (is.null(win)) {
    win = rep(1, n)
    win = win/sum(win)
  } else {
    if (length(win) != n){
      stop("The length of provided weight win does not match data dimension.")
    }
    if (!is.numeric(win) || any(!is.finite(win) | win < 0) ||
        !is.finite(sum(win)) || sum(win) <= 0) {
      stop("win must contain finite nonnegative weights with a positive, finite sum.")
    }
    win = win[t_ord]
    win_fit = win
    win = win/sum(win)
  }

  yin = yin[t_ord]
  xin = xin[t_ord, , drop=F]
  zin = zin[t_ord, , drop=F]
  tin = tin[t_ord, , drop=F]
  
  ## Bandwidth selection range
  bw_rn = 6
  bw1_base = n^{-0.175}/15*m
  if (is.null(bw.seq1)) bw.seq1 = seq(from = bw1_base/2, to = bw1_base*2, length.out = bw_rn)
  bw2_base = max(bw1_base*2, n^{-0.225}/2.3*m)
  if (is.null(bw.seq2)) bw.seq2 = seq(from = bw2_base/3*2, to = bw2_base*3/2, length.out = bw_rn)
  if (!is.numeric(bw.seq1) || !length(bw.seq1) ||
      any(!is.finite(bw.seq1) | bw.seq1 <= 0)) {
    stop("bw.seq1 must contain positive finite bandwidths.")
  }
  if (!is.numeric(bw.seq2) || !length(bw.seq2) ||
      any(!is.finite(2*bw.seq2) | bw.seq2 <= 0)) {
    stop("bw.seq2 must contain positive finite bandwidths.")
  }
  if (!is.null(zeta) &&
      (!is.numeric(zeta) || length(zeta) != 1L || !is.finite(zeta) || zeta < 0)) {
    stop("zeta must be a nonnegative finite number or NULL.")
  }
  
  ##### Part 1: Estimation of the linear part
  
  if (verbose) message('Part 1: Estimation of the linear part.')
  
  ## k-fold cross validation to choose h_1
  
  cv1 = array(Inf, dim = c(length(bw.seq1), kFolds));
  
  theFolds = SimpleFolds(1:n, kFolds)
  
  for (j in 1:length(bw.seq1)) {
    
    for (i in 1:kFolds) {
      
      ttest <- tin[theFolds[[i]], , drop=F]
      ytest <- yin[theFolds[[i]]]
      xtest <- xin[theFolds[[i]], , drop=F]
      ztest <- zin[theFolds[[i]], , drop=F]
      ttrain <- tin[-theFolds[[i]], , drop=F]
      ytrain <- yin[-theFolds[[i]]]
      xtrain <- xin[-theFolds[[i]], , drop=F]
      ztrain <- zin[-theFolds[[i]], , drop=F]
      wtrain <- win[-theFolds[[i]]]
      
      coef_cv1 = tryCatch(
        withCallingHandlers(
          CPPlwls2d_s1(bw = bw.seq1[j], kernel_type = kernel, win = wtrain,
                       tin = ttrain, yin = ytrain, xin = xtrain, zin = ztrain,
                       tout = ttest, npoly = npoly),
          warning = function(w) {
            if (startsWith(conditionMessage(w), "Cannot do the estimation with less than ")) {
              invokeRestart("muffleWarning")
            }
          }),
        error = function(err) NULL)
      if (is.null(coef_cv1)) next

      tid <- which(is.finite(coef_cv1[,1]))
      nan_rate <- (length(ytest) - length(tid)) / length(ytest)
      if (nan_rate >= 0.2) next
      beta_cv1 = colMeans(coef_cv1[tid, -c(1:(p+1)), drop=F])
      alp_cv1 = coef_cv1[tid, 1:(p+1), drop=F]
      
      yhat_cv1 = rowSums(cbind(1, xtest[tid, , drop=F]) * alp_cv1) + ztest[tid, , drop=F] %*% beta_cv1
      
      if (all(is.finite(yhat_cv1))) cv1[j,i] = mean((ytest[tid] - c(yhat_cv1))^2)
      
    }
  }
  
  cvMean = rowMeans(cv1)
  if (!any(is.finite(cvMean))) {
    stop("No Stage 1 bandwidth produced a usable fit in every fold.")
  }
  bopt1 = bw.seq1[which.min(cvMean)]
  
  ## Use the chosen bandwidth h_1 to estimate beta
  
  h_1= unname(bopt1)
  
  beta_est = CPPlwls2d_s1(bw = h_1, kernel_type = kernel, win = win,
                          tin = tin, yin = yin, xin = xin, zin = zin,
                          tout = tin, npoly = npoly)[,-c(1:(p+1)), drop=F]
  tid <- which(rowSums(!is.finite(beta_est)) == 0L)
  if (!length(tid)) stop("Stage 1 could not estimate the constant coefficients.")
  beta_hat = colMeans(beta_est[tid, , drop=F])
  
  #
  yin_s2 = c(yin - zin %*% beta_hat)
  
  if (verbose) message('  Bandwidth for Part 1: h_1 = ', h_1)
  
  ##### Part 2: Estimation of the nonparametric part
  
  if (verbose) message('Part 2: Estimation of the nonparametric part.')
  
  # Build the package's candidate pool for the revised two-pass Stage 2 CV.
  widths = unique(bw.seq2)
  pairs = expand.grid(ht = widths, hd = 2*widths)
  pairs = pairs[pairs$hd > 1.5*pairs$ht, , drop=FALSE]
  tunings = withCallingHandlers({
    if (is.null(zeta)) {
      cutoffs = vapply(widths, zetaFun, numeric(1L), tin = tin, yin_s2 = yin_s2,
                       xin = xin, win = win, npoly = npoly, nder = nder, kernel = kernel,
                       nRegGrid = nRegGrid)
      pairs$zeta = cutoffs[match(pairs$ht, widths)]
    } else {
      pairs$zeta = zeta
    }
    stage2_pool = do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
      pair = pairs[i, ]
      gap = pair$hd - pair$ht
      data.frame(pair, h2 = seq(pair$ht + gap/20, pair$hd - gap/2,
                               length.out = length(bw.seq2)), row.names = NULL)
    }))
    CVbandwidth(stage2_pool = stage2_pool, win = win, tin = tin, yin = yin_s2,
                       xin = xin, h_1 = h_1, npoly = npoly, nder = nder, kernel = kernel,
                       NbGrid = NbGrid, refined = TRUE, kFolds = kFolds, hkappa = hkappa,
                       RefiningStage = Refine, refine_tol = refine_tol,
                       refine_maxiter = refine_maxiter)
  }, warning = function(w) {
    if (startsWith(conditionMessage(w), "Cannot do the estimation with less than ")) {
      invokeRestart("muffleWarning")
    }
  })
  h_tau = tunings$selected$ht
  h_d = tunings$selected$hd
  h_2 = tunings$selected$h2
  zeta = tunings$selected$zeta

  ##
  if (verbose) {
    message('  Bandwidths for Part 2: ', 'h_tau = ', h_tau, '; h_d = ', h_d, '; h_2 = ', h_2)
    message('  Threshold: ', 'zeta = ', zeta)
  }
  
  ###
  obsGrid = tin
  ## cut in the region [h, 1-h]
  regGrid = lapply(seq_len(m), function(ell) {
    x = obsGrid[, ell]
    seq(max(min(x), h_tau), min(max(x), 1 - h_tau), length.out = nRegGrid)
  })
  regGrid = as.matrix(expand.grid(regGrid))
  
  # Get the mean function using the bandwidth estimated above:
  smcObj = CoefJump(tin = tin, yin = yin_s2, xin = xin, win = win_fit,
                    tout = regGrid, xout = NULL,
                    h_tau = h_tau, h_d = h_d, zeta = zeta, h_2 = h_2,
                    jumpcheck = T, npoly = npoly, nder = nder, 
                    kernel = kernel, NbGrid = NbGrid,
                    hkappa = hkappa,
                    h_1 = h_1, Refine = Refine,
                    refine_tol = refine_tol,
                    refine_maxiter = refine_maxiter,
                    verbose = verbose)
  
  alpha_hat <- sapply(smcObj$alp_est, function(z) z$alp.hat)
  yhat <- c(zin %*% beta_hat + rowSums(alpha_hat * cbind(1, xin)))
  
  finite = is.finite(yhat)
  mse <- mean((yhat[finite] - yin[finite])^2)
  
  if (verbose) message('MSE: ', mse)
  
  # Correspond the outputs to the inputs (reverse the ordering)
  alp_est = smcObj$alp_est
  for (j in 1:(p+1)) {
    alp_est[[j]]$gamma.hat[t_ord] = alp_est[[j]]$gamma.hat
    alp_est[[j]]$alp.hat[t_ord] = alp_est[[j]]$alp.hat
  }
  yhat[t_ord] = yhat
  
  
  ##
  res <- list(beta_hat = beta_hat, 
              alp_est = alp_est, 
              yhat = yhat, 
              mse = mse,
              tunning_parameters = list(h_1 = h_1, 
                                        h_tau = h_tau, 
                                        h_d = h_d, 
                                        h_2 = h_2,
                                        zeta = zeta, 
                                        rho_d = unname(smcObj$rho_d))
  )
  
  res$tuning_parameters = res$tunning_parameters
  res$refinement = smcObj$refinement
  return(res)
  
  
}

#' @title Varying coefficient model with jump points
#' @description Detect jumps and estimate varying coefficients at given bandwidths.
#' @param tin A matrix of observed index variables, with one variable per column.
#' @param yin A vector of observed responses.
#' @param xin A matrix of observed covariates, with one covariate per column.
#' @param win A vector of nonnegative observation weights. The default assigns
#'   equal weights.
#' @param tout A matrix of prediction index values. The default uses `tin`.
#' @param xout A matrix of prediction covariates. Supply one row per row of
#'   `tout` to obtain predicted responses.
#' @param h_tau The bandwidth for locating jumps.
#' @param h_d The bandwidth for estimating jump sizes.
#' @param h_2 The bandwidth for smoothing after subtracting the estimated jumps.
#' @param zeta The jump detection threshold. If `NULL`, calculate the threshold
#'   from the data at `h_tau`.
#' @param kernel The smoothing kernel. Choices are `"epan"` (Epanechnikov),
#'   `"rect"`, `"gauss"`, `"gausvar"`, and `"quar"`.
#' @param NbGrid The number of points per index dimension in the search grid.
#' @param npoly The polynomial degree argument. The current smoother is local
#'   linear.
#' @param nder The derivative order for the threshold calculation. The fitted
#'   coefficients and jump estimates are evaluated at order zero.
#' @param hkappa The multiplier of `h_tau` used to space candidate jumps.
#' @param Refine Whether to refine estimates using jumps in other index dimensions.
#' @param refine_tol The Hausdorff distance tolerance for refinement.
#' @param refine_maxiter The maximum number of refinement iterations.
#' @param jumpcheck Whether to require the absolute estimated jump size to exceed
#'   `zeta` after locating jumps.
#' @param verbose Whether to print fitting progress and detected jumps.
#' @param h_1 The first-stage bandwidth, if available. If both `h_1` and
#'   `rho_d_override` are omitted, use the original standalone offset.
#' @param rho_d_override An optional nonnegative offset for estimating jump sizes.
#'   If supplied, it takes precedence over the offset calculated from `h_1`.
#' @return A list containing the bandwidths, threshold, offset, and estimates.
#'   \describe{
#'     \item{alp_est}{Per-coefficient estimates including jump locations, signed
#'     sizes, and coefficient values in observed and prediction row order.}
#'     \item{muout}{Predicted responses when `xout` is supplied.}
#'     \item{refinement}{Refinement status, iterations, and jump-location trace.}
#'   }
#' @md
#' @export
CoefJump <- function(tin,
                     yin,
                     xin,
                     win = NULL,
                     tout = NULL,
                     xout = NULL,
                     h_tau,
                     h_d,
                     h_2,
                     zeta = NULL,
                     kernel= c("epan", "rect", "gauss", "gausvar", "quar"),
                     NbGrid = 101,
                     npoly = 1,
                     nder = 0,
                     hkappa = 2,
                     Refine = FALSE,
                     refine_tol = 1e-4,
                     refine_maxiter = 10,
                     jumpcheck = TRUE,
                     verbose = TRUE,
                     h_1 = NULL,
                     rho_d_override = NULL) {

  kernel = match.arg(kernel)
  if (!is.matrix(tin) || !is.numeric(tin) || ncol(tin) < 1L ||
      nrow(tin) < 6L || any(!is.finite(tin))) {
    stop("tin must be a finite numeric matrix with at least six rows and one column.")
  }
  n = nrow(tin)
  p = ncol(xin)
  m = ncol(tin)
  if (!is.matrix(xin) || !is.numeric(xin) || nrow(xin) != n ||
      !is.numeric(yin) || length(yin) != n) {
    stop("xin and yin must contain one row and one response per observation in tin.")
  }

  if (is.null(tout)) tout = tin
  if (!is.matrix(tout) || !is.numeric(tout) || ncol(tout) != m || any(!is.finite(tout))) {
    stop("tout must be a finite numeric matrix with the same number of columns as tin.")
  }
  if (is.numeric(xout) && is.null(dim(xout)) && p == 1L) xout = matrix(xout, ncol = 1L)
  if (!is.null(xout) && (!is.matrix(xout) || !is.numeric(xout) ||
                       ncol(xout) != p || nrow(xout) != nrow(tout))) {
    stop("xout must have one row per prediction and the same number of columns as xin.")
  }
  if (length(NbGrid) != 1L || !is.finite(NbGrid) || NbGrid < 2L || NbGrid != floor(NbGrid)) {
    stop("NbGrid must be an integer of at least two.")
  }
  if (!is.numeric(h_tau) || length(h_tau) != 1L || !is.finite(h_tau) || h_tau <= 0 ||
      !is.numeric(h_d) || length(h_d) != 1L || !is.finite(h_d) || h_d <= 0) {
    stop("h_tau and h_d must be finite positive bandwidths.")
  }
  if (!is.null(h_2) &&
      (!is.numeric(h_2) || length(h_2) != 1L || !is.finite(h_2) || h_2 <= 0)) {
    stop("h_2 must be a finite positive bandwidth.")
  }
  if (!is.numeric(hkappa) || length(hkappa) != 1L || !is.finite(hkappa) || hkappa < 0) {
    stop("hkappa must be a finite nonnegative number.")
  }

  t_ord = order(tin[, 1])
  if (is.null(win)) {
    win = rep(1 / n, n)
  } else {
    if (!is.numeric(win) || length(win) != n || any(!is.finite(win) | win < 0)) {
      stop("win must contain one finite nonnegative weight per observation.")
    }
    win = win[t_ord]
    total = sum(win)
    if (!is.finite(total) || total <= 0) stop("win must have a positive, finite sum.")
    # Keep the already normalized training weights supplied by Stage 2 CV.
    if (!is.null(h_2)) win = win / total
  }
  tin = tin[t_ord, , drop = FALSE]
  yin = yin[t_ord]
  xin = xin[t_ord, , drop = FALSE]

  if (is.null(zeta)) {
    zeta = zetaFun(bw = h_tau, tin = tin, yin_s2 = yin, xin = xin, win = win,
                   npoly = npoly, nder = nder, kernel = kernel)
  }
  if (!is.numeric(zeta) || length(zeta) != 1L || !is.finite(zeta) || zeta < 0) {
    stop("zeta must be a finite nonnegative threshold.")
  }

  if (!is.null(rho_d_override)) {
    jump_offset = rho_d_override
  } else if (is.null(h_1)) {
    jump_offset = 0.25 * (h_tau^2 + sqrt(log(n) / (n * h_tau)) * h_tau)
  } else {
    if (!is.numeric(h_1) || length(h_1) != 1L || !is.finite(h_1) || h_1 <= 0) {
      stop("h_1 must be a finite positive number.")
    }
    a_n = sqrt(m) * h_tau + sqrt(log(n) / (n * h_tau^m)) +
      sqrt(m) * h_1 + sqrt(log(n) / (n * h_1^m))
    jump_offset = 0.01 * h_tau * a_n * log(n)
  }
  if (!is.numeric(jump_offset) || length(jump_offset) != 1L ||
      !is.finite(jump_offset) || jump_offset < 0) {
    stop("The jump-size offset must be a finite nonnegative number.")
  }

  ##### Searching Stage

  if (verbose) message('  Searching Stage starts...')

  yyin <- yin

  res <- vector(mode = 'list', length = p+1)
  names(res) <- paste0('alpha', c(0:p))

  rho_d = NULL
  cached_grids = vector('list', m)

  for (ell in 1:m) {

    tin_dm = tin
    tin_dm[, c(1, ell)] = tin[, c(ell, 1)]
    tord = order(tin_dm[, 1])
    tin_dm = tin_dm[tord, ,drop=F]
    xin_dm = xin[tord, ,drop=F]
    yin_dm = yin[tord]
    win_dm = win[tord]

    # Generate basic grids for jump detection.
    obsGrid = tin_dm
    jumpGrid = apply(obsGrid, 2, function(x) {
      seq(max(min(x), h_tau), min(max(x), 1 - h_tau), length.out = NbGrid)
    })
    D_h <- jumpGrid[, 1]
    othergrid = as.list(as.data.frame(jumpGrid[, -1, drop = FALSE]))
    jumpGrid[, c(1, m)] = jumpGrid[, c(m, 1)]
    jumpGrid = as.matrix(expand.grid(as.data.frame(jumpGrid)))
    jumpGrid[, c(1, m)] = jumpGrid[, c(m, 1)] # the first column varies the slowest

    ## Local linear estimate based on one-sided kernels
    alp_est_lr = CPPlwls2d_s2_LR(bw = h_tau, kernel_type = kernel, win = win_dm,
                                 tin = tin_dm, yin = yin_dm, xin = xin_dm, tout = jumpGrid, npoly = npoly)
    alp_est_left = alp_est_lr[, 1:(p+1), drop = FALSE]
    alp_est_right = alp_est_lr[, -c(1:(p+1)), drop = FALSE]

    cached_grids[[ell]] = list(jumpGrid = jumpGrid, D_h = D_h, othergrid = othergrid,
                              difference = alp_est_right - alp_est_left,
                              tin = tin_dm, xin = xin_dm, yin = yin_dm, win = win_dm)

    for (j in 1:(p+1)) {

      ## Integrate the signed contrast over the other coordinates.
      alpj_diff = cached_grids[[ell]]$difference[, j]
      alpj_diff_abs = abs(colMeans(matrix(alpj_diff, ncol = length(D_h))))

      alpj_diff_time = D_h[order(-alpj_diff_abs)]
      alpj_diff_size = alpj_diff_abs[order(-alpj_diff_abs)]

      ## Only consider contrasts above the threshold.
      alpj_diff_time = alpj_diff_time[which(alpj_diff_size > zeta)]
      alpj_jumptime = numeric(0)
      while (length(alpj_diff_time)) {
        alpj_jumptime = c(alpj_jumptime, alpj_diff_time[1])
        alpj_diff_time = alpj_diff_time[abs(alpj_diff_time - alpj_diff_time[1]) > hkappa * h_tau]
      }
      alpj_jumptime = sort(alpj_jumptime)

      res[[j]][[ell]] = list(jumptime = NULL, jumpsize = NULL)
      if (length(alpj_jumptime)) {
        rho_d = c(rho = unname(jump_offset))
        jumpset_l = c(alpj_jumptime - rho_d)
        jumpset_r = c(alpj_jumptime + rho_d)
        jumpset_l_grid = as.matrix(expand.grid(c(othergrid, list(jumpset_l))))
        jumpset_r_grid = as.matrix(expand.grid(c(othergrid, list(jumpset_r))))
        if (m > 1L) {
          jumpset_l_grid = jumpset_l_grid[, c(m, 1:(m-1)), drop = FALSE]
          jumpset_r_grid = jumpset_r_grid[, c(m, 1:(m-1)), drop = FALSE]
        }

        ## Signed jump sizes at bandwidth h_d
        alpj_est_lr_l = CPPlwls2d_s2_LR(bw = h_d, kernel_type = kernel, win = win_dm,
                                       tin = tin_dm, yin = yin_dm, xin = xin_dm,
                                       tout = jumpset_l_grid, npoly = npoly)
        alpj_est_lr_r = CPPlwls2d_s2_LR(bw = h_d, kernel_type = kernel, win = win_dm,
                                       tin = tin_dm, yin = yin_dm, xin = xin_dm,
                                       tout = jumpset_r_grid, npoly = npoly)
        alpj_jumpsize_h_d = alpj_est_lr_r[, p+1+j] - alpj_est_lr_l[, j]
        alpj_jumpsize_h_d = colMeans(matrix(alpj_jumpsize_h_d, ncol = length(jumpset_l)))

        keep = is.finite(alpj_jumpsize_h_d)
        if (jumpcheck) keep = keep & abs(alpj_jumpsize_h_d) > zeta
        alpj_jumptime = alpj_jumptime[keep]
        alpj_jumpsize_h_d = alpj_jumpsize_h_d[keep]

        if (length(alpj_jumptime)) {
          res[[j]][[ell]] = list(jumptime = alpj_jumptime, jumpsize = alpj_jumpsize_h_d)
        }
      }
    }
  }

  ##### Refining Stage

  initial_jump_sets = lapply(res, function(term) lapply(term, `[[`, 'jumptime'))
  seen_states = list(initial_jump_sets)
  refinement_trace = list()
  update_trace = list()
  iterations = 0L
  refinement_status = 'not_applicable'
  bw_amp = 1 / 3

  if (Refine && m >= 2L) {
    if (!is.numeric(refine_tol) || length(refine_tol) != 1L || !is.finite(refine_tol) ||
        refine_tol < 0 || !is.numeric(refine_maxiter) || length(refine_maxiter) != 1L ||
        !is.finite(refine_maxiter) || refine_maxiter < 1L || refine_maxiter != floor(refine_maxiter)) {
      stop("Refinement requires a nonnegative tolerance and a positive integer iteration limit.")
    }
    if (verbose) message('  Refining Stage starts...')
    refinement_status = 'iteration_limit'

    for (refine_iter in seq_len(refine_maxiter)) {
      iterations = refine_iter
      old_jumps = lapply(res, function(term) lapply(term, `[[`, 'jumptime'))

      for (ell in 1:m) {
        grid = cached_grids[[ell]]
        tin_dm = grid$tin
        xin_dm = grid$xin
        yin_dm = grid$yin
        win_dm = grid$win
        jumpGrid = grid$jumpGrid
        othergrid = grid$othergrid
        D_h = grid$D_h

        for (j in 1:(p+1)) {

          ## Exclude neighborhoods of other same-coefficient jumps.
          valid_idx = rep(TRUE, nrow(jumpGrid))
          for (k in seq_len(m)[-ell]) {
            column = if (k == 1L) ell else k
            for (tau in res[[j]][[k]]$jumptime) {
              valid_idx[abs(jumpGrid[, column] - tau) <= bw_amp * h_tau] = FALSE
            }
          }
          update_trace[[length(update_trace) + 1L]] = list(
            iter = refine_iter, coefficient = j - 1L, coordinate = ell,
            retained_fraction = mean(valid_idx), retained_nodes = sum(valid_idx),
            total_nodes = length(valid_idx))

          ## Integrate the signed contrast over the retained grid.
          retained = matrix(valid_idx, ncol = length(D_h))
          alpj_diff = matrix(grid$difference[, j], ncol = length(D_h))
          alpj_diff[!retained] = 0
          counts = colSums(retained)
          alpj_diff_abs = colSums(alpj_diff) / counts
          alpj_diff_abs[counts == 0L] = 0
          alpj_diff_abs = abs(alpj_diff_abs)

          alpj_diff_time = D_h[order(-alpj_diff_abs)]
          alpj_diff_size = alpj_diff_abs[order(-alpj_diff_abs)]

          ## Only consider contrasts above the threshold.
          alpj_diff_time = alpj_diff_time[which(alpj_diff_size > zeta)]
          alpj_jumptime = numeric(0)
          while (length(alpj_diff_time)) {
            alpj_jumptime = c(alpj_jumptime, alpj_diff_time[1])
            alpj_diff_time = alpj_diff_time[abs(alpj_diff_time - alpj_diff_time[1]) > hkappa * h_tau]
          }
          alpj_jumptime = sort(alpj_jumptime)

          res[[j]][[ell]] = list(jumptime = NULL, jumpsize = NULL)
          if (length(alpj_jumptime)) {
            rho_d = c(rho = unname(jump_offset))
            jumpset_l = c(alpj_jumptime - rho_d)
            jumpset_r = c(alpj_jumptime + rho_d)
            jumpset_l_grid = as.matrix(expand.grid(c(othergrid, list(jumpset_l))))
            jumpset_r_grid = as.matrix(expand.grid(c(othergrid, list(jumpset_r))))
            if (m > 1L) {
              jumpset_l_grid = jumpset_l_grid[, c(m, 1:(m-1)), drop = FALSE]
              jumpset_r_grid = jumpset_r_grid[, c(m, 1:(m-1)), drop = FALSE]
            }

            ## Signed jump sizes at bandwidth h_d
            alpj_est_lr_l = CPPlwls2d_s2_LR(bw = h_d, kernel_type = kernel, win = win_dm,
                                           tin = tin_dm, yin = yin_dm, xin = xin_dm,
                                           tout = jumpset_l_grid, npoly = npoly)
            alpj_est_lr_r = CPPlwls2d_s2_LR(bw = h_d, kernel_type = kernel, win = win_dm,
                                           tin = tin_dm, yin = yin_dm, xin = xin_dm,
                                           tout = jumpset_r_grid, npoly = npoly)
            alpj_jumpsize_h_d = alpj_est_lr_r[, p+1+j] - alpj_est_lr_l[, j]
            alpj_jumpsize_h_d = colMeans(matrix(alpj_jumpsize_h_d, ncol = length(jumpset_l)))

            keep = is.finite(alpj_jumpsize_h_d)
            if (jumpcheck) keep = keep & abs(alpj_jumpsize_h_d) > zeta
            alpj_jumptime = alpj_jumptime[keep]
            alpj_jumpsize_h_d = alpj_jumpsize_h_d[keep]

            if (length(alpj_jumptime)) {
              res[[j]][[ell]] = list(jumptime = alpj_jumptime, jumpsize = alpj_jumpsize_h_d)
            }
          }
        }
      }

      new_jumps = lapply(res, function(term) lapply(term, `[[`, 'jumptime'))
      max_dist = 0
      for (j in 1:(p+1)) {
        for (ell in 1:m) {
          t_old = old_jumps[[j]][[ell]]
          t_new = new_jumps[[j]][[ell]]
          if (is.null(t_old) && is.null(t_new)) {
            dist = 0
          } else if (is.null(t_old) || is.null(t_new)) {
            dist = Inf
          } else {
            dist1 = max(sapply(t_old, function(t) min(abs(t - t_new))))
            dist2 = max(sapply(t_new, function(t) min(abs(t - t_old))))
            dist = max(dist1, dist2)
          }
          max_dist = max(max_dist, dist)
        }
      }
      previous_match = which(vapply(seen_states, identical, TRUE, y = new_jumps))
      cycle_length = if (length(previous_match))
        refine_iter - (utils::tail(previous_match, 1L) - 1L) else NA_integer_
      refinement_trace[[refine_iter]] = list(iter = refine_iter, hausdorff = max_dist,
                                              jump_sets = new_jumps, cycle_length = cycle_length)
      seen_states[[length(seen_states) + 1L]] = new_jumps
      if (max_dist < refine_tol) {
        refinement_status = 'converged'
        if (verbose) message('  Refining Stage converged in ', refine_iter, ' iteration(s).')
        break
      }
    }
    if (verbose && refinement_status == 'iteration_limit') message('  Refining stage fails to converge.')
  }

  if (verbose) message('  Final jump estimates:')

  for (ell in 1:m) {
    grid = cached_grids[[ell]]
    tin_dm = grid$tin
    xin_dm = grid$xin
    yin_dm = grid$yin
    win_dm = grid$win
    othergrid = grid$othergrid

    for (j in 1:(p+1)) {
      alpj_jumptime = res[[j]][[ell]]$jumptime

      ## Confirm the final signed sizes before adjusting the response.
      if (length(alpj_jumptime)) {
        rho_d = c(rho = unname(jump_offset))
        jumpset_l = c(alpj_jumptime - rho_d)
        jumpset_r = c(alpj_jumptime + rho_d)
        jumpset_l_grid = as.matrix(expand.grid(c(othergrid, list(jumpset_l))))
        jumpset_r_grid = as.matrix(expand.grid(c(othergrid, list(jumpset_r))))
        if (m > 1L) {
          jumpset_l_grid = jumpset_l_grid[, c(m, 1:(m-1)), drop = FALSE]
          jumpset_r_grid = jumpset_r_grid[, c(m, 1:(m-1)), drop = FALSE]
        }

        ## Signed jump sizes at bandwidth h_d
        alpj_est_lr_l = CPPlwls2d_s2_LR(bw = h_d, kernel_type = kernel, win = win_dm,
                                       tin = tin_dm, yin = yin_dm, xin = xin_dm,
                                       tout = jumpset_l_grid, npoly = npoly)
        alpj_est_lr_r = CPPlwls2d_s2_LR(bw = h_d, kernel_type = kernel, win = win_dm,
                                       tin = tin_dm, yin = yin_dm, xin = xin_dm,
                                       tout = jumpset_r_grid, npoly = npoly)
        alpj_jumpsize_h_d = alpj_est_lr_r[, p+1+j] - alpj_est_lr_l[, j]
        alpj_jumpsize_h_d = colMeans(matrix(alpj_jumpsize_h_d, ncol = length(jumpset_l)))

        keep = is.finite(alpj_jumpsize_h_d)
        if (jumpcheck) keep = keep & abs(alpj_jumpsize_h_d) > zeta
        alpj_jumptime = alpj_jumptime[keep]
        alpj_jumpsize_h_d = alpj_jumpsize_h_d[keep]

        if (length(alpj_jumptime)) {
          res[[j]][[ell]] = list(jumptime = alpj_jumptime, jumpsize = alpj_jumpsize_h_d)
          ysubstr <- sapply(tin[, ell], function(z) sum(alpj_jumpsize_h_d * (z >= alpj_jumptime)))
          yyin <- yyin - ysubstr * cbind(1, xin)[, j]
        } else {
          res[[j]][[ell]] = list(jumptime = NULL, jumpsize = NULL)
        }
      }

      if (verbose) {
        if (length(alpj_jumptime)) {
          message('    alpha_', j-1, ' dimension ', ell, ' at ',
                   paste(alpj_jumptime, collapse = ', '), ' with size ',
                   paste(alpj_jumpsize_h_d, collapse = ', '))
        } else {
          message('    alpha_', j-1, ' dimension ', ell, ' has no jump.')
        }
      }
    }
  }

  refinement = list(enabled = Refine, applicable = m >= 2L, iterations = iterations,
                    status = refinement_status, trace = refinement_trace, updates = update_trace,
                    initial_jump_sets = initial_jump_sets, bw_amp = bw_amp, max_iter = refine_maxiter,
                    tolerance = refine_tol, empty_action = 'zero', cycle_action = 'continue',
                    integral = FALSE)
  # Stage 2 CV reuses the adjusted response while tuning h_2.
  if (is.null(h_2)) {
    return(list(alp_est = res, adjusted = yyin, rho_d = rho_d, refinement = refinement))
  }

  # alp: the smoothed alpha curves evaluated at tin
  gamma = CPPlwls2d_s2(bw = h_2, kernel_type = kernel, win = win,
                       tin = tin, yin = yyin, xin = xin, tout = tin, npoly = npoly)

  # convert alpha to truncated tout
  gamma_out = CPPlwls2d_s2(bw = h_2, kernel_type = kernel, win = win,
                           tin = tin, yin = yyin, xin = xin, tout = tout, npoly = npoly)

  original_order = order(t_ord)
  for (j in 1:(p+1)) {

    res[[j]]$gamma.hat <- gamma[original_order,j]
    res[[j]]$gamma.hat_out <- gamma_out[,j]

    jump = rep(0, dim(tin)[1])
    jump_out = rep(0, dim(tout)[1])

    for (ell in 1:m) {
      if (!is.null(res[[j]][[ell]]$jumptime))
        jump = jump + sapply(tin[, ell], function(z) sum(res[[j]][[ell]]$jumpsize * (z >= res[[j]][[ell]]$jumptime)))
      if (!is.null(res[[j]][[ell]]$jumptime))
        jump_out = jump_out + sapply(tout[, ell], function(z) sum(res[[j]][[ell]]$jumpsize * (z >= res[[j]][[ell]]$jumptime)))
    }

    res[[j]]$alp.hat <- (gamma[,j] + jump)[original_order]
    res[[j]]$alp.hat_out <- gamma_out[,j] + jump_out

  }


  if (is.null(xout)) {
    muout <- NULL
  } else {
    alp_out <- do.call(cbind, lapply(res, function(z) z$alp.hat_out))
    muout <- rowSums(alp_out * cbind(1, xout))
  }


  return(list(alp_est = res,
              muout = muout,
              h_tau = h_tau,
              h_d = h_d,
              h_2 = h_2,
              zeta = zeta,
              rho_d = rho_d,
              refinement = refinement))
}

SimpleFolds <- function(yy, k=10) {
  if (length(yy) > 1)
    allSamp <- sample(yy)
  else
    allSamp <- yy
  
  n <- length(yy)
  nEach <- n %/% k
  samp <- list()
  length(samp) <- k
  for (i in seq_along(samp)) {
    if (nEach > 0)
      samp[[i]] <- allSamp[1:nEach + (i - 1) * nEach]
    else
      samp[[i]] <- numeric(0)
  }
  restSamp <- allSamp[seq(nEach * k + 1, length(allSamp), length.out=length(allSamp) - nEach * k)]
  restInd <- sample(k, length(restSamp))
  for (i in seq_along(restInd)) {
    sampInd <- restInd[i]
    samp[[sampInd]] <- c(samp[[sampInd]], restSamp[i])
  }
  
  return(samp)
}

######################## Calculate threshold for change point detection

zetaFun <- function(bw, alpha = 0.05, tin, yin_s2, xin, win,
                    npoly = 1, nder = 0, kernel = 'epan',
                    nRegGrid = 101, cutoff = max, test_point = NULL) {
  n <- nrow(xin)
  K_Epa_r <- function(u, r) 0.75 * (1 - u^2) * u^r * (abs(u) <= 1)
  K_Epa2_r <- function(u, r) (0.75 * (1 - u^2))^2 * u^r * (abs(u) <= 1)
  nu0 <- stats::integrate(K_Epa_r, 0, 1, r = 0)$value
  nu1 <- stats::integrate(K_Epa_r, 0, 1, r = 1)$value
  nu2 <- stats::integrate(K_Epa_r, 0, 1, r = 2)$value
  mu0 <- stats::integrate(K_Epa2_r, 0, 1, r = 0)$value
  mu1 <- stats::integrate(K_Epa2_r, 0, 1, r = 1)$value
  mu2 <- stats::integrate(K_Epa2_r, 0, 1, r = 2)$value

  coef_hat <- CPPlwls2d_s2(bw = bw, tin = tin, yin = yin_s2, xin = xin, win = win,
                           tout = tin, kernel_type = kernel, npoly = npoly, nder = nder)
  design <- cbind(1, xin)
  yhat <- rowSums(coef_hat * design)
  yid <- which(is.finite(yhat))
  sigma2 <- mean((yhat[yid] - yin_s2[yid])^2)

  f.T <- apply(tin, 2L, function(t) {
    regGrid <- if (is.null(test_point)) {
      seq(max(min(t), bw), min(max(t), 1 - bw), length.out = nRegGrid)
    } else test_point
    df <- stats::density(t, kernel = 'rectangular')
    cutoff(stats::approx(df$x, df$y, xout = regGrid)$y)
  })
  Gamma <- crossprod(design) / n
  Lambdaj <- 2 * sigma2 / f.T *
    (nu2^2 * mu0 - 2 * nu1 * nu2 * mu1 + nu1^2 * mu2) / (nu0 * nu2 - nu1^2)^2 *
    cutoff(1 / diag(Gamma))
  if (!all(is.finite(Lambdaj) & Lambdaj > 0)) {
    stop('Cannot estimate a positive threshold scale at h_tau = ', bw, call. = FALSE)
  }
  stats::qnorm(1 - alpha / 2) * sqrt(max(Lambdaj) / (n * bw))
}


######################## Cross validation bandwidth selection for Part 2

CVbandwidth <- function(stage2_pool, win, tin, yin, xin,
                        npoly = 1, nder = 0, kernel = 'epan', NbGrid,
                        refined = TRUE, kFolds = 5, hkappa = 2,
                        RefiningStage = TRUE, h_1 = NULL, refine_tol = 1e-4,
                        refine_maxiter = 10) {
  folds <- SimpleFolds(seq_len(nrow(tin)), kFolds)
  detections <- new.env(parent = emptyenv())
  score <- function(candidates) {
    score_vcmcp_candidates(candidates, folds, tin, yin, xin, win, npoly, nder, kernel,
                           NbGrid, refined, RefiningStage, hkappa, h_1, refine_tol,
                           refine_maxiter, detections)
  }
  profile_stage2_cv(stage2_pool, score)
}


score_vcmcp_candidates <- function(candidates, folds, tin, yin, xin, win,
                                   npoly, nder, kernel, NbGrid, refined, RefiningStage,
                                   hkappa, h_1, refine_tol, refine_maxiter, detections) {
  n <- nrow(tin)
  sum_loss <- length(unique(lengths(folds))) > 1L
  cost <- matrix(Inf, nrow(candidates), length(folds))
  for (k in seq_along(folds)) {
    ids <- folds[[k]]
    train <- setdiff(seq_len(n), ids)
    tin_train <- tin[train, , drop = FALSE]
    xin_train <- xin[train, , drop = FALSE]
    tin_test <- tin[ids, , drop = FALSE]
    xin_test <- xin[ids, , drop = FALSE]
    for (i in seq_len(nrow(candidates))) {
      cc <- candidates[i, ]
      key <- paste(k, sprintf('%.17g', cc$ht), sprintf('%.17g', cc$hd),
                   sprintf('%.17g', cc$zeta), sep = '_')
      pred <- tryCatch({
        det <- detections[[key]]
        if (is.null(det)) {
          det <- CoefJump(tin = tin_train, yin = yin[train], xin = xin_train, win = win[train],
                          tout = tin_test, xout = xin_test,
                          h_tau = cc$ht, h_d = cc$hd, h_2 = NULL, zeta = cc$zeta,
                          kernel = kernel, NbGrid = NbGrid, npoly = npoly, nder = nder,
                          hkappa = hkappa, Refine = RefiningStage, refine_tol = refine_tol,
                          refine_maxiter = refine_maxiter, jumpcheck = refined,
                          verbose = FALSE, h_1 = h_1)
          detections[[key]] <- det[c('alp_est', 'adjusted')]
        }
        alpha <- CPPlwls2d_s2(cc$h2, kernel, win[train], tin_train, det$adjusted,
                              xin_train, tin_test, npoly = npoly) + jump_matrix(det$alp_est, tin_test)
        rowSums(alpha * cbind(1, xin_test))
      }, error = function(error) rep(NA_real_, length(ids)))
      stopifnot(length(pred) == length(ids))
      if (all(is.finite(pred))) {
        squared <- (yin[ids] - pred)^2
        cost[i, k] <- if (sum_loss) sum(squared) else mean(squared)
      }
    }
  }
  scores <- rowMeans(cost)
  if (!any(is.finite(scores))) {
    stop('No candidate predicts the required CV observations.', call. = FALSE)
  }
  best <- which(scores == min(scores))
  chosen <- best[ceiling(length(best) / 2)]
  list(selected = candidates[chosen, , drop = FALSE])
}


profile_stage2_candidates <- function(stage2_pool) {
  profile <- unique(stage2_pool[c('ht', 'hd', 'zeta')])
  profile$h2 <- sqrt(profile$ht * profile$hd)
  profile[c('ht', 'hd', 'h2', 'zeta')]
}


conditional_stage2_candidates <- function(stage2_pool, chosen) {
  matching <- stage2_pool$ht == chosen$ht & stage2_pool$hd == chosen$hd &
    stage2_pool$zeta == chosen$zeta
  pool_h2 <- stage2_pool$h2[matching]
  pool_h2 <- pool_h2[chosen$ht < pool_h2 & pool_h2 < chosen$hd]
  h2 <- sort(unique(c(chosen$h2, pool_h2)))

  # Fall back to an even interior grid when the winning triple has few widths.
  if (length(h2) < 5L) {
    h2 <- seq(chosen$ht, chosen$hd, length.out = 7L)[2:6]
  }
  stopifnot(anyDuplicated(h2) == 0L, all(chosen$ht < h2 & h2 < chosen$hd))
  conditional <- chosen[rep(1L, length(h2)), , drop = FALSE]
  conditional$h2 <- h2
  rownames(conditional) <- NULL
  conditional
}


profile_stage2_cv <- function(stage2_pool, score) {
  keys <- c('ht', 'hd', 'h2', 'zeta')
  stopifnot(is.data.frame(stage2_pool), nrow(stage2_pool) > 0L,
            all(keys %in% names(stage2_pool)),
            all(is.finite(as.matrix(stage2_pool[keys]))),
            all(stage2_pool$ht > 0 & stage2_pool$ht < stage2_pool$hd),
            all(stage2_pool$h2 > 0), all(stage2_pool$zeta >= 0))
  profile <- profile_stage2_candidates(stage2_pool)
  first <- score(profile)
  score(conditional_stage2_candidates(stage2_pool, first$selected))
}


jump_matrix <- function(est, tin) {
  out <- matrix(0, nrow(tin), length(est))
  for (j in seq_along(est)) {
    for (ell in seq_len(ncol(tin))) {
      tau <- est[[j]][[ell]][['jumptime']]
      dd <- est[[j]][[ell]][['jumpsize']]
      if (length(tau)) {
        out[, j] <- out[, j] + vapply(tin[, ell], function(t) sum(dd * (t >= tau)), 0.)
      }
    }
  }
  out
}

#' Simulated data for the one-index and two-index README examples
#'
#' Each example contains 2,000 observations generated with data seed 201.
#'
#' @format Calling \code{data(syn_data_1d)} or \code{data(syn_data_2d)}
#'   loads four matrices. The columns of \code{tin} are the index variables,
#'   \code{yin} contains the response, \code{xin} has two columns of
#'   covariates with varying coefficients, and \code{zin} has three columns
#'   of covariates with constant coefficients in the one-index example and
#'   two in the two-index example.
#' @name syn_data
#' @aliases syn_data_2d tin yin xin zin
#' @docType data
NULL
