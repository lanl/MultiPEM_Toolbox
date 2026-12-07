########################################################################
# extract_estimates.r
#
# Grouped, both-scale extraction of fitted quantities onto p_cal. Given a
# point estimate (MLE / MAP) or the posterior-sample matrix, walk the canonical
# block layout (param_blocks.r) and return, for every block, the values on BOTH
# the optimization (sampling) scale -- exactly as the optimizer / sampler holds
# them -- and the native (reporting) scale, applying the same native conversions
# the reporting code uses:
#   identity   -> unchanged (calp, EIV)
#   theta0     -> pc$tau (if itransform) then pc$transform (bound back-transform)
#   exp        -> exp() (source/path variance components, FGSN LambdaSq, A scale)
#   chol_cov   -> native_scale::obs_err_native (variance + upper-tri correlations)
#   beta/betat -> native_scale::coef_native via the coefficient-transform spec
#                 (Option A) attached per phenomenology
#   fgsn       -> Alpha identity, LambdaSq exp(), Omega identity
#
# The optimization-scale values are what any re-evaluation (forward model,
# predict, imputation) consumes; native values are for reporting/inspection only
# and are never fed back into the forward model. Results attach per stage, with
# DISTINCT keys so a 2-stage calibration->event run keeps both:
#   calibration / joint single-stage: p_cal$est$mle / $map / $post
#   new-event 2nd stage:              p_cal$est$mle_0 / $map_0 / $post_0
# Each is a list(opt=, native=, blocks=) where `blocks` carries one record per
# param_blocks() block: {group, hh, rr, tt, idx, labels, opt, native}. A point
# estimate ($mle / $mle_0) additionally carries $uq -- the co-located MLE
# covariance / observed-information object that quantifies it. est_native()
# fetches one block's native value for a consumer.
#
# PURE: no printing, no side effects, never errors (short vectors / missing
# Bayesian tail / absent spec degrade gracefully, mirroring param_blocks.r's
# guard philosophy). Depends only on param_blocks.r + native_scale.r, which the
# drivers source into the same frame.
#
# © 2023. Triad National Security, LLC. All rights reserved.
# This program was produced under U.S. Government contract
# 89233218CNA000001 for Los Alamos National Laboratory (LANL), which
# is operated by Triad National Security, LLC for the U.S. Department
# of Energy/National Nuclear Security Administration. All rights in
# the program are reserved by Triad National Security, LLC, and the
# U.S. Department of Energy/National Nuclear Security Administration.
# The Government is granted for itself and others acting on its behalf
# a nonexclusive, paid-up, irrevocable worldwide license in this
# material to reproduce, prepare derivative works, distribute copies
# to the public, perform publicly and display publicly, and to permit
# others to do so.
########################################################################

#' Native-scale theta0 from the optimization-scale vector: pc$tau (when
#' itransform) then pc$transform (the bound back-transform). Reproduces the
#' theta0 native conversion used in predict.r / print_sumstats*.
.es_theta0_native <- function(theta0, pc) {
  if (isTRUE(.pb_get(pc, "itransform")) && !is.null(.pb_get(pc, "tau"))) {
    theta0 <- pc$tau(theta0, pc = pc)
  }
  if (!is.null(.pb_get(pc, "itheta0_bounds")) && !is.null(.pb_get(pc, "transform"))) {
    theta0 <- pc$transform(theta0, pc = pc)
  }
  theta0
}

#' FGSN block -> native: Alpha identity, LambdaSq (2nd entry) exp(), Omega
#' identity. Matches the print_sumstats FGSN section.
.es_fgsn_native <- function(v) {
  if (length(v) >= 2) v[2] <- exp(v[2])
  v
}

#' Convert ONE block's values to native scale. `vals` is a numeric vector (point
#' estimate) or a matrix whose columns are the block's positions (posterior
#' draws, rows = draws). Dispatches on block$native; row-wise for the whole-vector
#' transforms (theta0, chol_cov) so a draw matrix maps draw by draw.
.es_block_native <- function(vals, block, pc) {
  tag <- block$native
  if (is.null(tag) || tag == "identity") return(vals)
  mat <- !is.null(dim(vals))
  if (tag == "exp") return(exp(vals))
  if (tag == "beta" || tag == "betat") {
    spec <- if (tag == "beta") .pb_get(pc$h[[block$hh]], "beta_transform")
            else               .pb_get(pc$h[[block$hh]], "betat_transform")
    return(coef_native(vals, spec, pc))
  }
  if (tag == "fgsn") {
    if (mat) { return(t(apply(vals, 1, .es_fgsn_native))) }
    return(.es_fgsn_native(vals))
  }
  if (tag == "theta0") {
    f <- function(v) .es_theta0_native(v, pc)
    return(.es_rowwise(vals, f, mat))
  }
  if (tag == "chol_cov") {
    Rh <- .pb_int(pc$h[[block$hh]], "Rh")
    f <- function(v) obs_err_native(v, Rh)
    return(.es_rowwise(vals, f, mat))
  }
  vals
}

#' Apply a whole-vector native function `f` to a point vector, or draw-by-draw to
#' a sample matrix (rows = draws), returning a matrix with the same row count.
#' Explicit row loop (not apply) so single-column / single-row blocks keep their
#' orientation.
.es_rowwise <- function(vals, f, mat) {
  if (!mat) return(f(vals))
  nr <- nrow(vals)
  first <- f(vals[1, ])
  out <- matrix(NA_real_, nrow = nr, ncol = length(first))
  out[1, ] <- first
  if (nr > 1) for (r in 2:nr) out[r, ] <- f(vals[r, ])
  out
}

#' Internal walker shared by extract_estimates (point) and extract_samples
#' (matrix). `X` is a numeric vector or a matrix whose COLUMNS are parameters.
.es_walk <- function(X, pc, layout) {
  mat <- !is.null(dim(X))
  P <- if (mat) ncol(X) else length(X)
  bl <- param_blocks(pc, layout)
  native <- X
  blocks <- vector("list", 0L)
  for (b in bl) {
    idx <- b$idx
    idx <- idx[idx >= 1 & idx <= P]        # drop out-of-range (e.g. MLE vector
    if (!length(idx)) next                 # has no Bayesian FGSN/A tail)
    o <- if (mat) X[, idx, drop = FALSE] else X[idx]
    n <- .es_block_native(o, b, pc)
    if (mat) native[, idx] <- n else native[idx] <- n
    blocks[[length(blocks) + 1L]] <- list(
      group = b$group, hh = b$hh, rr = b$rr, tt = b$tt,
      idx = idx, labels = b$labels, opt = o, native = n)
  }
  list(opt = X, native = native, blocks = blocks)
}

#' Grouped both-scale extraction of a point estimate (MLE or MAP). `x` is the
#' optimization-scale parameter vector. Returns list(opt=, native=, blocks=).
#' @param layout "calibration" (default) or "event" (theta0 + calp only).
extract_estimates <- function(x, pc, layout = c("calibration", "event")) {
  layout <- match.arg(layout)
  .es_walk(as.numeric(x), pc, layout)
}

#' Grouped both-scale extraction of the posterior-sample matrix `mpi` (rows =
#' draws, columns = parameters, in param_blocks order). Returns list(opt=mpi,
#' native=<native-scale draws>, blocks=) with per-block draw submatrices.
extract_samples <- function(mpi, pc, layout = c("calibration", "event")) {
  layout <- match.arg(layout)
  if (is.null(dim(mpi))) mpi <- matrix(mpi, ncol = 1)
  .es_walk(mpi, pc, layout)
}

#' Fetch one block's native-scale value from an extracted estimate object `est`
#' (as returned by extract_estimates / extract_samples), matching on `group` plus
#' the optional phenomenology/response/emplacement indices. Returns the block's
#' `$native` (a vector for a point estimate, a draws x width submatrix for a
#' posterior `est`) or NULL when `est` is NULL / has no blocks / no block matches
#' -- so a reporting caller can fall back to its inline computation. hh/rr/tt
#' default to NA (not matched), which is right for the single blocks (theta0,
#' calp, EIV, FGSN); pass them to disambiguate the per-(hh,rr[,tt]) blocks
#' (beta, betat, eps, A). Pure.
est_native <- function(est, group, hh = NA, rr = NA, tt = NA) {
  if (is.null(est) || is.null(est$blocks)) return(NULL)
  for (b in est$blocks) {
    if (!identical(b$group, group)) next
    if (!is.na(hh) && !(!is.na(b$hh) && b$hh == hh)) next
    if (!is.na(rr) && !(!is.na(b$rr) && b$rr == rr)) next
    if (!is.na(tt) && !(!is.na(b$tt) && b$tt == tt)) next
    return(b$native)
  }
  NULL
}

#' Fetch one block's optimization-scale value from an extracted estimate object
#' `est` (as returned by extract_estimates / extract_samples), matching on
#' `group` plus the optional phenomenology/response/emplacement indices. Returns
#' the block's `$opt` (a vector for a point estimate, a draws x width submatrix
#' for a posterior `est`) or NULL when `est` is NULL / has no blocks / no block
#' matches -- so a reporting caller can fall back to its inline computation.
#' hh/rr/tt default to NA (not matched), which is right for the single blocks
#' (theta0, calp, EIV, FGSN); pass them to disambiguate the per-(hh,rr[,tt])
#' blocks (beta, betat, eps, A). Pure.
est_opt <- function(est, group, hh = NA, rr = NA, tt = NA) {
  if (is.null(est) || is.null(est$blocks)) return(NULL)
  for (b in est$blocks) {
    if (!identical(b$group, group)) next
    if (!is.na(hh) && !(!is.na(b$hh) && b$hh == hh)) next
    if (!is.na(rr) && !(!is.na(b$rr) && b$rr == rr)) next
    if (!is.na(tt) && !(!is.na(b$tt) && b$tt == tt)) next
    return(b$opt)
  }
  NULL
}
