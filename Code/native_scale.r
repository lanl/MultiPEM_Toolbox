########################################################################
# native_scale.r
#
# Shared native-scale constructors for the MultiPEM error/variance model. These
# centralize math shared, byte-identically, across several places:
#   - the Cholesky-factor -> covariance construction (exp(log-SD) on the
#     diagonal, raw off-diagonals, Sigma = t(L) %*% L) in log_likelihood_cal.r,
#     glog_likelihood_cal.r, info_likelihood_{cal,0}.r, make_par_0.r, predict.r,
#     ess_cov.r, and the obs_err_cov closure in each print_sumstats.r;
#   - the exp(log-variance) -> variance converter for the source/path variance
#     components;
#   - the theta0 bound-transform Jacobian diagonal (the `dx_b` block) re-inlined
#     in glog_likelihood_{0,cal}.r, glog_prior{,_0}.r, info_likelihood_0.r, and
#     observed_information_0.r (twice);
#   - the treatment of numerically singular information matrices used by
#     info_likelihood_{cal,0}.r: a generalized inverse to eliminate nuisance
#     parameters (nuisance_ginv), and a covariance with undefined entries for
#     parameters of interest (interest_cov).
#
# Every such consumer calls these instead of re-deriving the math, so value and
# downstream derivative/reporting can never silently drift. The VALUE is bit-for-
# bit identical to the obs_err_cov closure and the log_likelihood_cal construction
# (validated against both). Container type is parameterized (`sparse`) so
# the sparse-Matrix likelihood callers and the base-matrix reporting caller share
# one definition.
#
# Inversion of the error covariance (IOmega = chol2inv(chol(Sigma))) is
# intentionally NOT done here -- it stays with the callers; only the duplicated Sigma CONSTRUCTION is
# centralized.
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

#' Build the upper-triangular Cholesky-style factor L from a packed parameter
#' block: the first Rh entries are log standard deviations (exp -> diagonal),
#' the next choose(Rh,2) entries are the raw upper-triangular off-diagonals.
#' @param x packed parameter vector (length >= Rh + choose(Rh,2)); only the
#'   leading Rh + choose(Rh,2) entries are used.
#' @param Rh number of responses (matrix dimension).
#' @param sparse TRUE -> Matrix::Diagonal (matches log_likelihood_cal.r et al.);
#'   FALSE -> base diag() (matches the obs_err_cov reporting closure). The two
#'   produce numerically identical Sigma.
chol_factor <- function(x, Rh, sparse = FALSE) {
  d <- exp(x[1:Rh])
  if (sparse) {
    L <- Matrix::Diagonal(Rh, d)
  } else {
    L <- diag(d, nrow = Rh)
  }
  if (Rh > 1) {
    L[upper.tri(L)] <- x[Rh + seq_len(choose(Rh, 2))]
  }
  L
}

#' Observational-error COVARIANCE matrix Sigma = t(L) %*% L from the packed
#' Cholesky block. `sparse=TRUE` returns a Matrix (for the likelihood/info/
#' predict paths); `sparse=FALSE` a base matrix (reporting path). Numerically
#' identical to the direct `L_h = Diagonal/diag(...); Sigma_h = t(L_h)%*%L_h`
#' construction.
cov_from_chol <- function(x, Rh, sparse = FALSE) {
  L <- chol_factor(x, Rh, sparse)
  t(L) %*% L
}

#' Reporting variant: variances followed by the upper-triangular correlations,
#' exactly reproducing the per-app print_sumstats.r `obs_err_cov(x, Rh)` closure.
#' Returns the length-Rh variance vector when Rh == 1.
obs_err_native <- function(x, Rh) {
  Sigma_h <- cov_from_chol(x, Rh, sparse = FALSE)
  varp <- diag(Sigma_h)
  if (Rh > 1) {
    Sd_h   <- diag(1 / sqrt(varp))
    Corr_h <- Sd_h %*% Sigma_h %*% Sd_h
    c(varp, Corr_h[upper.tri(Corr_h)])
  } else {
    varp
  }
}

#' Variance components: log-variance (sampling scale) -> variance (native).
#' Centralizes the bare `exp(...)` the likelihood/predict/reporting paths apply
#' to the source/path VC blocks and the FGSN LambdaSq / VC-prior-scale A entries.
vc_native <- function(v) exp(v)

#' Diagonal of the theta0 bound-transform Jacobian (the `dx_b` vector). Exactly
#' reproduces the block re-inlined in glog_likelihood_{0,cal}.r, glog_prior{,_0}.r,
#' info_likelihood_0.r, and observed_information_0.r:
#'   lower-bounded-only:  dnotExp(x)
#'   upper-bounded-only: -dnotExp(x)
#'   bounded both sides:  dnotExp(x) * theta0_range / (1 + notExp(x))^2
#' @param x the (post-tau, pre-bound-transform) theta0 vector the caller holds.
#' @param pc environment supplying notExp/dnotExp, itheta0_bounds, theta0_range,
#'   ntheta0 (as attached by prepro/transform.r).
theta0_bound_jacobian <- function(x, pc, bounds = pc$itheta0_bounds) {
  # `bounds` is the itheta0_bounds list (lower / upper / both index sets). It
  # defaults to pc$itheta0_bounds but can be supplied explicitly -- e.g. from
  # t_cal in observed_information_0.r's bounded-optimization branch, where the
  # bound index sets live on t_cal while notExp/dnotExp/theta0_range are on pc.
  ith0 <- bounds
  dx_b <- rep(1, pc$ntheta0)
  if (length(ith0[[1]]) > 0) {
    dx_b[ith0[[1]]] <- pc$dnotExp(x[ith0[[1]]])
  }
  if (length(ith0[[2]]) > 0) {
    dx_b[ith0[[2]]] <- -pc$dnotExp(x[ith0[[2]]])
  }
  if (length(ith0[[3]]) > 0) {
    tau <- pc$notExp(x[ith0[[3]]])
    dx_b[ith0[[3]]] <- pc$dnotExp(x[ith0[[3]]]) * pc$theta0_range / (1 + tau)^2
  }
  dx_b
}

#' Generalized inverse of a NUISANCE-parameter information matrix `A`, used in
#' place of chol2inv(chol(A)) when the Cholesky factorization fails or `A` is
#' numerically singular (singular_info). Eliminating nuisance parameters from an information matrix requires B' A^- B, where B is
#' their cross-information with the parameters of interest. A direction in which
#' the data carry no information about the nuisance parameters (A v = 0) also has
#' B' v = 0, because the joint information matrix is positive semi-definite, so it
#' contributes nothing and is excluded. Every other direction is inverted without
#' modification. (Raising the null eigenvalues to a small positive value instead,
#' as Matrix::nearPD does, also alters weakly determined directions that DO
#' contribute, and corrupts the result.)
#'
#' `A` is first scaled to unit diagonal so that the null-direction test does not
#' depend on the units of the parameters.
#'
#' NOT for parameters of interest: there a null direction means infinite variance,
#' which excluding it would report as zero. Use interest_cov for those.
#' @param A symmetric information matrix (base or Matrix).
#' @param tol relative eigenvalue threshold (after scaling) for a null direction.
#' @return list(inv = generalized inverse (Matrix), nnull = directions excluded).
nuisance_ginv <- function(A, tol = 1e-12) {
  A <- as.matrix(A)
  A <- (A + t(A)) / 2
  s <- sqrt(pmax(diag(A), 0))
  ok <- s > 0
  G <- matrix(0, nrow(A), ncol(A))
  nkeep <- 0
  if (any(ok)) {
    s <- s[ok]
    ev <- eigen(A[ok, ok, drop = FALSE] / tcrossprod(s), symmetric = TRUE)
    keep <- ev$values > tol * max(ev$values)
    nkeep <- sum(keep)
    U <- ev$vectors[, keep, drop = FALSE] / s
    G[ok, ok] <- U %*% (t(U) / ev$values[keep])
  }
  list(inv = forceSymmetric(Matrix(G, sparse = FALSE, doDiag = FALSE)),
       nnull = nrow(A) - nkeep)
}

#' Is the information matrix `A` numerically singular? Tested after scaling to unit
#' diagonal, so a parameter that is merely imprecise (a small diagonal entry) does
#' not count. Rounding error can let chol() succeed on a singular matrix, in which
#' case its inverse is arbitrary: "variances" taken from it are meaningless, and
#' using it to eliminate nuisance parameters corrupts the remaining information.
#' @param A symmetric information matrix (base or Matrix).
#' @param tol relative eigenvalue threshold.
singular_info <- function(A, tol = 1e-12) {
  A <- as.matrix(A)
  s <- sqrt(pmax(diag(A), 0))
  if (!all(is.finite(A)) || any(s == 0)) return(TRUE)
  ev <- eigen(A / tcrossprod(s), symmetric = TRUE, only.values = TRUE)$values
  min(ev) <= tol * max(ev)
}

#' Covariance matrix of the parameters OF INTEREST from their information matrix
#' `A`, used in place of chol2inv(chol(A)) when the Cholesky factorization fails or
#' `A` is numerically singular (singular_info).
#' The data do not determine a parameter that contributes to a null direction of
#' `A`: its variance is infinite, and its row and column are returned as NA (the
#' summaries then print "SE undefined"). A parameter that does not contribute to
#' any null direction keeps its finite variance.
#' @param A symmetric information matrix (base or Matrix).
#' @param tol relative eigenvalue threshold (after scaling to unit diagonal) for a
#'   null direction; also the squared loading above which a parameter contributes.
#' @return covariance (Matrix) with NA for undetermined parameters, or NULL if `A`
#'   has non-finite entries.
interest_cov <- function(A, tol = 1e-12) {
  A <- as.matrix(A)
  if (!all(is.finite(A))) return(NULL)
  A <- (A + t(A)) / 2
  s <- sqrt(pmax(diag(A), 0))
  ok <- which(s > 0)
  V <- matrix(NA_real_, nrow(A), ncol(A))
  if (length(ok) > 0) {
    s <- s[ok]
    ev <- eigen(A[ok, ok, drop = FALSE] / tcrossprod(s), symmetric = TRUE)
    keep <- ev$values > tol * max(ev$values)
    U <- ev$vectors[, keep, drop = FALSE] / s
    W <- U %*% (t(U) / ev$values[keep])
    undet <- rowSums(ev$vectors[, !keep, drop = FALSE]^2) > tol
    W[undet, ] <- NA_real_
    W[, undet] <- NA_real_
    V[ok, ok] <- W
  }
  forceSymmetric(Matrix(V, sparse = FALSE, doDiag = FALSE))
}

#' Apply the theta0 bound transform to confidence limits, leaving undefined (NA)
#' limits undefined. pc$transform is elementwise but does not accept NA when more
#' than one parameter shares a bound type.
#' @param x theta0 limits on the unbounded scale; may contain NA.
#' @param pc environment supplying transform and its bound settings.
transform_limits <- function(x, pc) {
  na <- is.na(x)
  x[na] <- 0
  x <- pc$transform(x, pc = pc)
  x[na] <- NA_real_
  x
}

# ---- coefficient-transform spec (Option A) ------------------------------------
# A single per-phenomenology declaration of which forward-model coefficients are
# notExp-reparametrized is the ONE source of truth for the native-scale conversion
# that reporting (print_sumstats) and extraction (extract_estimates) apply. The
# reparametrization is a property of the forward model (seismic -notExp, optical
# +notExp, ...), so the spec is keyed by forward-model name in an app-level
# registry (co-located with forward.r) and attached per phenomenology from
# pc$h[[hh]]$f. The forward model itself still receives OPTIMIZATION-scale
# coefficients and applies notExp internally; these helpers only produce the native
# value for display/storage -- they are never fed back into the forward model.

#' Apply a coefficient-transform `spec` to a parameter sub-vector, producing native
#' scale. `spec` is a list of entries, each list(idx=, sign=): position idx becomes
#' sign * notExp(value); every other position is unchanged. The per-element map is
#' `x[idx] <- sign * notExp(x[idx])` with sign in {1,-1}, so a +1 entry gives
#' `notExp(y)` and a -1 entry `-notExp(y)`. `x` may be
#' a numeric vector (point estimate; position = index) or a matrix whose COLUMNS are
#' the coefficients (posterior draws; position = column). NULL/empty spec returns x
#' unchanged. Pure; uses pc$notExp (the canonical transform.r copy).
coef_native <- function(x, spec, pc) {
  if (is.null(spec) || !length(spec)) return(x)
  mat <- !is.null(dim(x))
  n <- if (mat) ncol(x) else length(x)
  for (e in spec) {
    k <- e$idx
    if (is.null(k) || is.na(k) || k < 1 || k > n) next
    if (mat) {
      x[, k] <- e$sign * pc$notExp(x[, k])
    } else {
      x[k] <- e$sign * pc$notExp(x[k])
    }
  }
  x
}

#' Attach per-phenomenology coefficient-transform specs onto pc from a forward-model
#' -keyed `registry` (a named list: forward-model-name -> list(beta=<entries>,
#' betat=<entries>), each entry list(idx=, sign=)). For each phenomenology hh, the
#' distinct forward-model names in pc$h[[hh]]$f are looked up and their entries
#' unioned into pc$h[[hh]]$beta_transform (common-coefficient block) and
#' $betat_transform (emplacement block); NULL when the model(s) declare none. Pure;
#' returns pc. This is the attach step for the Option A single source of truth.
attach_coef_transform <- function(pc, registry) {
  if (is.null(registry) || !length(registry)) return(pc)
  H <- pc$H
  if (is.null(H) || is.na(H) || H < 1) return(pc)
  for (hh in seq_len(H)) {
    f <- pc$h[[hh]]$f
    if (is.null(f)) next
    bt <- NULL; btt <- NULL
    for (nm in unique(f)) {
      r <- registry[[nm]]
      if (is.null(r)) next
      # exact [[ ]] lookup: `r$beta` would partial-match a `betat`-only entry
      # ("beta" is a prefix of "betat") and wrongly populate beta_transform.
      if (!is.null(r[["beta"]]))  bt  <- c(bt,  r[["beta"]])
      if (!is.null(r[["betat"]])) btt <- c(btt, r[["betat"]])
    }
    pc$h[[hh]]$beta_transform  <- bt
    pc$h[[hh]]$betat_transform <- btt
  }
  # discard any memoized coef_reparam_merged results computed before the
  # transform spec was attached (keys are only valid once beta_transform/
  # betat_transform are in place)
  if( !is.null(pc$coef_reparam_cache) ) pc$coef_reparam_cache <- new.env(parent = emptyenv())
  pc
}

#' Merged-space coefficient-reparam list for one (hh, rr, tt): maps each
#' beta_transform / betat_transform entry's per-response index to its position in
#' the forward model's MERGED coefficient vector beta_t, so the forward models /
#' jacobians can apply notExp at the spec-declared coefficient instead of a
#' hardcoded literal. The mapping mirrors the beta_t assembly in the likelihood/
#' gradient code: when only one block is present beta_t equals that block and the
#' index is used directly; when both are merged, beta_transform entries map through
#' ibetar and betat_transform entries through ibetatr (keyed (tt-1)*Rh+rr). Returns
#' an ordered list of list(idx=, sign=) in beta_t space, or NULL if no reparam
#' applies / the spec is absent. Pure; `has_betar`/`has_betatr` tell which blocks
#' the caller assembled into beta_t for this (rr, tt).
coef_reparam_merged <- function(pc, hh, rr, tt, has_betar, has_betatr) {
  # Memoize on pc$coef_reparam_cache (an environment): the merged-space spec
  # depends only on (hh, rr, tt, has_betar, has_betatr) and fixed pc fields, so
  # it is constant across likelihood/gradient evaluations. Computing it once per
  # key and reusing removes the per-evaluation list construction from the hot
  # loop. The list(v=) wrapper lets a NULL result (no reparametrization) cache
  # too. Absent cache (e.g. a bare pc) falls back to a fresh computation.
  cache <- pc$coef_reparam_cache
  if (!is.null(cache)) {
    key <- paste(hh, rr, tt, has_betar, has_betatr, sep = ":")
    hit <- cache[[key]]
    if (!is.null(hit)) return(hit$v)
  }
  bt  <- pc$h[[hh]]$beta_transform
  btt <- pc$h[[hh]]$betat_transform
  out <- list()
  if (has_betar && !has_betatr) {            # beta_t = betar
    for (e in bt)  out[[length(out) + 1L]] <- e
  } else if (!has_betar && has_betatr) {     # beta_t = betatr
    for (e in btt) out[[length(out) + 1L]] <- e
  } else if (has_betar && has_betatr) {      # merged via ibetar / ibetatr
    k <- (tt - 1L) * pc$h[[hh]]$Rh + rr
    for (e in bt)
      out[[length(out) + 1L]] <- list(idx = pc$h[[hh]]$ibetar[[k]][e$idx],  sign = e$sign)
    for (e in btt)
      out[[length(out) + 1L]] <- list(idx = pc$h[[hh]]$ibetatr[[k]][e$idx], sign = e$sign)
  }
  res <- if (!length(out)) NULL else out
  if (!is.null(cache)) cache[[key]] <- list(v = res)
  res
}
