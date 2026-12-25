########################################################################
# reference_prior.r
#
# Reference (Jeffreys) prior for the forward model coefficients of one response.
#
# For a regression with independent, equal-variance errors the reference prior on
# the coefficients beta is proportional to sqrt(det(J'J)), where J is the Jacobian
# of the forward model with respect to beta at the benchmark design points. It is
# the volume element of the surface of fitted curves, so it is uniform over curves
# rather than over coefficients, and it does not depend on the parameterization.
# Coefficient values that barely change the fitted curve (an unbounded amplitude,
# a step function, no effect at all) therefore receive little weight.
#
# J is evaluated by the application's own Jacobian function on the coefficients
# the optimizer and samplers use, so no further change of variables is needed.
#
#   - The design is that of the benchmark sources only. New-event data are
#     excluded, so single-stage and two-stage analyses use the same prior.
#   - The prior depends on the benchmark covariates, not on the measured responses.
#   - Yields treated as errors-in-variables, and calibration parameters, enter at
#     their nominal values in the data.
#   - Source and path effects are not accounted for.
#
# An application prior function uses this by accepting a fourth argument, which
# identifies the coefficient block, and returning lp_ref() or lq_ref() for it.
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

# Smallest relative QR pivot for which J is treated as having full rank. Below it
# the determinant is rounding error, and the prior density is taken to be zero.
.ref_rank_tol <- 1e-10

#' Call a coefficient prior function, or its gradient, passing the block index to
#' functions that accept it (a fourth argument).
#' @param f prior function, called as f(beta, pc, spec) or f(beta, pc, spec, index).
#' @param index list(hh=, rr=, tt=); tt is NULL for common coefficients.
eval_coef_prior <- function(f, beta, pc, spec, index) {
  if (length(formals(f)) > 3L) f(beta, pc, spec, index) else f(beta, pc, spec)
}

#' Key of a coefficient block in pc$ref_prior.
ref_key <- function(index)
  paste(index$hh, index$rr, if (is.null(index$tt)) 0L else index$tt, sep = ":")

#' Forward model Jacobian function and arguments at the benchmark design points of
#' one coefficient block.
#' @return list(g = Jacobian function, params = its second argument).
ref_design <- function(pc, index) {
  hh <- index$hh; rr <- index$rr; tt <- index$tt
  h <- pc$h[[hh]]
  label <- paste0("Phenomenology ", hh, ", Response ", rr,
                  if (!is.null(tt)) paste0(", Emplacement ", tt))
  if (is.null(pc$gfm)) {
    stop("Reference prior requires forward model gradients (igrad = TRUE).",
         call. = FALSE)
  }
  has_beta <- pc$pbeta > 0 && h$pbeta[rr] > 0
  has_betat <- pc$ptbeta > 0 && !is.null(h$pbetat) &&
    any(vapply(h$pbetat, function(p) p[rr] > 0, logical(1)))
  if (has_beta && has_betat) {
    stop("Reference prior requires all coefficients of a response to be either ",
         "common or emplacement-dependent (", label, ").", call. = FALSE)
  }

  sources <- if (is.null(tt)) seq_len(h$nsource) else h$sourceht[[tt]]
  if (!is.null(h$nev)) sources <- sources[!h$nev[sources]]
  sources <- sources[vapply(sources, function(ii) h$n[[ii]][rr] > 0, logical(1))]
  X <- lapply(sources, function(ii) {
    X_i <- h$X[[ii]][[rr]]
    X_i <- if (is.null(X_i)) matrix(0, h$n[[ii]][rr], 0) else
      as.matrix(X_i[, vapply(X_i, is.numeric, logical(1)), drop = FALSE])
    # nominal yield of a source with an errors-in-variables yield
    if (!is.null(h$eiv) && ii <= length(h$eiv) && !is.null(h$eiv[[ii]])) {
      X_i <- cbind(W = rep(pc$eiv_w[h$eiv[[ii]]], h$n[[ii]][rr]), X_i)
    }
    X_i
  })
  X <- do.call(rbind, X)
  rownames(X) <- NULL

  params <- c(list(
    pbeta = if (is.null(tt)) h$pbeta[rr] else h$pbetat[[tt]][rr],
    X = X, cal = FALSE, ncalp = 0,
    iresp = if (is.null(h$iResponse)) FALSE else h$iResponse[rr],
    notExp = pc$notExp, dnotExp = pc$dnotExp,
    coef_reparam = coef_reparam_merged(pc, hh, rr, if (is.null(tt)) 1L else tt,
                                       is.null(tt), !is.null(tt))
  ), h$llpars)
  design <- list(g = pc$gfm[[h$g[rr]]], params = params)

  # The design must be able to determine the coefficients. Check at a few fixed
  # values, since any one of them may be uninformative.
  informative <- vapply(1:10, function(k)
    is.finite(ref_logdet(2 * sin(k * seq_len(params$pbeta)), design)), logical(1))
  if (!any(informative)) {
    stop("The benchmark data have too few distinct covariate values to define a ",
         "reference prior for ", params$pbeta, " coefficients (", label, ").",
         call. = FALSE)
  }
  design
}

#' Build pc$ref_prior: the design of every coefficient block whose prior function
#' takes a block index.
attach_ref_prior <- function(pc) {
  pc$ref_prior <- list()
  add <- function(index, name) {
    if (length(formals(pc$flp[[name]])) > 3L)
      pc$ref_prior[[ref_key(index)]] <- ref_design(pc, index)
  }
  for (hh in seq_len(pc$H)) {
    h <- pc$h[[hh]]
    for (rr in seq_len(h$Rh)) {
      if (!is.null(h$lp_beta) && h$pbeta[rr] > 0)
        add(list(hh = hh, rr = rr, tt = NULL), h$lp_beta$f[rr])
      for (tt in seq_along(h$lp_betat)) {
        if (!is.null(h$lp_betat[[tt]]) && h$pbetat[[tt]][rr] > 0)
          add(list(hh = hh, rr = rr, tt = tt), h$lp_betat[[tt]]$f[rr])
      }
    }
  }
  pc
}

#' QR factorization of the Jacobian with columns scaled to unit length, or NULL if
#' it is not finite or not of full rank.
ref_qr <- function(beta, design) {
  J <- design$g(beta, design$params)
  if (!all(is.finite(J)) || nrow(J) < ncol(J)) return(NULL)
  s <- sqrt(colSums(J^2))
  if (!all(is.finite(s)) || any(s == 0)) return(NULL)
  qr_J <- qr(J / rep(s, each = nrow(J)), LAPACK = TRUE)
  r <- abs(diag(qr_J$qr))
  if (min(r) < .ref_rank_tol) return(NULL)
  list(qr = qr_J, r = r, s = s)
}

#' log(sqrt(det(J'J))), or -Inf where J is not of full rank.
ref_logdet <- function(beta, design) {
  f <- ref_qr(beta, design)
  if (is.null(f)) return(-Inf)
  sum(log(f$r)) + sum(log(f$s))
}

#' Log density (up to a constant) of the reference prior for one block.
lp_ref <- function(beta, pc, index)
  ref_logdet(beta, pc$ref_prior[[ref_key(index)]])

#' Gradient of lp_ref: component k is trace(J^+ dJ/dbeta_k), where J^+ is the
#' pseudoinverse of J. dJ/dbeta_k is a central difference of the analytic Jacobian.
lq_ref <- function(beta, pc, index) {
  design <- pc$ref_prior[[ref_key(index)]]
  f <- ref_qr(beta, design)
  if (is.null(f)) return(rep(NaN, length(beta)))
  vapply(seq_along(beta), function(k) {
    step <- 6e-6 * max(1, abs(beta[k]))
    up <- down <- beta
    up[k] <- up[k] + step
    down[k] <- down[k] - step
    dJ <- (design$g(up, design$params) - design$g(down, design$params)) /
      (up[k] - down[k])
    if (all(dJ == 0)) return(0)
    sum(diag(qr.coef(f$qr, dJ / rep(f$s, each = nrow(dJ)))))
  }, numeric(1))
}

#' Move a starting value for MAP optimization to where the reference prior is
#' positive. The likelihood can be maximized where a block's Jacobian is not of full
#' rank (for example at a step function), and the prior density is zero there. The
#' coefficients of such a block that enter the model nonlinearly are halved together
#' until the rank is full, which keeps ratios such as the location of a step.
#' @param x starting value (optimization scale; may include trailing prior
#'   parameters).
ref_start <- function(x, pc) {
  if (length(pc$ref_prior) == 0) return(x)
  for (b in param_blocks(pc)) {
    if (!(b$group %in% c("beta", "betat"))) next
    index <- list(hh = b$hh, rr = b$rr, tt = if (b$group == "betat") b$tt)
    design <- pc$ref_prior[[ref_key(index)]]
    if (is.null(design)) next
    beta <- x[b$idx]
    if (!all(is.finite(beta)) || is.finite(ref_logdet(beta, design))) next
    J <- function(z) design$g(z, design$params)
    typical <- sin(seq_along(beta))
    nonlinear <- vapply(seq_along(beta), function(k) {
      z <- typical
      z[k] <- z[k] + 1
      any(J(z) != J(typical))
    }, logical(1))
    for (i in 1:60) {
      beta[nonlinear] <- beta[nonlinear] / 2
      if (is.finite(ref_logdet(beta, design))) break
    }
    if (is.finite(ref_logdet(beta, design))) x[b$idx] <- beta
  }
  x
}
