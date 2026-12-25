########################################################################
#                                                                      #
# Tests for reference_prior.r: exact values and gradients on models    #
# with known answers, invariance to the parameterization, boundedness  #
# of the posterior mass, the benchmark design used, and MAP starting   #
# values.                                                              #
#                                                                      #
# © 2023. Triad National Security, LLC. All rights reserved.           #
# This program was produced under U.S. Government contract             #
# 89233218CNA000001 for Los Alamos National Laboratory (LANL), which   #
# is operated by Triad National Security, LLC for the U.S. Department  #
# of Energy/National Nuclear Security Administration. All rights in    #
# the program are reserved by Triad National Security, LLC, and the    #
# U.S. Department of Energy/National Nuclear Security Administration.  #
# The Government is granted for itself and others acting on its behalf #
# a nonexclusive, paid-up, irrevocable worldwide license in this       #
# material to reproduce, prepare derivative works, distribute copies   #
# to the public, perform publicly and display publicly, and to permit  #
# others to do so.                                                     #
#                                                                      #
########################################################################

local({
  suppressPackageStartupMessages(library(Matrix))
  source(file.path(tdir, "transform.r"), local = TRUE)
  source(file.path(tdir, "param_blocks.r"), local = TRUE)
  source(file.path(tdir, "native_scale.r"), local = TRUE)
  source(file.path(tdir, "reference_prior.r"), local = TRUE)

  close <- function(a, b, label, tol = 1e-7) {
    if (length(a) != length(b) || !all(is.finite(a)) ||
        max(abs(a - b) / (1 + abs(b))) > tol) {
      stop(sprintf("%s: got %s; expected %s", label,
                   paste(signif(a, 8), collapse = ", "),
                   paste(signif(b, 8), collapse = ", ")), call. = FALSE)
    }
  }

  # Exponential decay a exp(-k t): sqrt(det(J'J)) is |a| times a function of k.
  # In log(a), the density gains the factor a (change of variables).
  time <- c(0.2, 0.5, 1, 2, 4)
  decay <- list(params = list(), g = function(b, p)
    cbind(exp(-b[2] * time), -b[1] * time * exp(-b[2] * time)))
  decay_log <- list(params = list(), g = function(b, p)
    cbind(exp(b[1] - b[2] * time), -time * exp(b[1] - b[2] * time)))
  exact <- function(a, k) {
    e <- exp(-2 * k * time)
    log(a) + 0.5 * log(sum(e) * sum(time^2 * e) - sum(time * e)^2)
  }
  for (b in list(c(2, 0.7), c(30, 0.1), c(0.01, 3))) {
    close(ref_logdet(b, decay), exact(b[1], b[2]), "Reference prior value")
    close(ref_logdet(c(log(b[1]), b[2]), decay_log),
          exact(b[1], b[2]) + log(b[1]), "Reference prior reparameterization")
  }

  # A model like the seismic one: linear terms plus a bounded, transformed
  # amplitude times a logistic curve.
  z <- c(-1.2, -0.6, -0.3, 0, 0.1, 0.3, 0.5, 0.9, -0.9, 0.7)
  range <- c(1, 3, 2, 5, 4, 2, 6, 1, 4, 3)
  sigmoid <- function(b, p) {
    q <- plogis(b[4] * p$X[, "z"] + b[5])
    slope <- -notExp(b[3]) * q * (1 - q)
    cbind(1, p$X[, "range"], -dnotExp(b[3]) * q, slope * p$X[, "z"], slope)
  }

  # Benchmark data in three sources, plus a new event that must not be used. The
  # second response has the first covariate only; the third source has an
  # errors-in-variables yield W; Station is not numeric.
  frame <- function(i) data.frame(Station = letters[i], range = range[i], z = z[i])
  pc <- new.env()
  pc$H <- 1L; pc$ntheta0 <- 0L; pc$ncalp <- 0L; pc$nsource <- 1L
  pc$pbeta <- 6L; pc$ptbeta <- 0L; pc$pvc_1 <- 0L; pc$pvc_2 <- 0L
  pc$nmpars <- 10L; pc$notExp <- notExp; pc$dnotExp <- dnotExp
  pc$eiv <- TRUE; pc$eiv_w <- 2.5
  pc$gfm <- list(
    sigmoid = sigmoid,
    yield = function(b, p) matrix(p$X[, "W"], ncol = 1L)
  )
  pc$h <- list(list(
    Rh = 2L, nsource = 4L, pbeta = c(5L, 1L), nev = c(FALSE, FALSE, FALSE, TRUE),
    n = list(c(4L, 0L), c(6L, 0L), c(0L, 2L), c(1L, 1L)),
    X = list(list(frame(1:4), NULL), list(frame(5:10), NULL), list(NULL, NULL),
             list(data.frame(Station = "x", range = 1e6, z = 1e6),
                  data.frame(W = 1e6))),
    eiv = list(NULL, NULL, 1L, NULL), g = c("sigmoid", "yield"),
    lp_beta = list(f = c("ref", "ref"), g = c("ref", "ref"))
  ))
  pc$flp <- list(ref = function(beta, p, spec, index) p$lp_ref(beta, p, index))
  pc$lp_ref <- lp_ref
  pc$lq_ref <- lq_ref
  pc <- attach_ref_prior(pc)
  design <- pc$ref_prior[["1:1:0"]]
  if (!identical(unname(design$params$X), unname(cbind(range, z))) ||
      !identical(colnames(design$params$X), c("range", "z")) ||
      !identical(unname(pc$ref_prior[["1:2:0"]]$params$X), matrix(2.5, 2L, 1L))) {
    stop("Reference prior does not use the benchmark design", call. = FALSE)
  }

  index <- list(hh = 1L, rr = 1L, tt = NULL)
  for (b in list(c(0, -1, 0.5, 3, -0.4), c(5, 2, -1.5, -2, 1), c(1, 1, 2, 1, 4))) {
    # det(J'J) is the sum of the squared 5 x 5 minors of J (Cauchy-Binet), which is
    # accurate where forming J'J is not
    J <- sigmoid(b, design$params)
    scale <- sqrt(colSums(J^2))
    minors <- utils::combn(nrow(J), 5L, function(i) det(J[i, ] / rep(scale, each = 5L)))
    close(eval_coef_prior(pc$flp$ref, b, pc, NULL, index),
          0.5 * log(sum(minors^2)) + sum(log(scale)), "Reference prior determinant")
    close(lq_ref(b, pc, index), numDeriv::grad(lp_ref, b, pc = pc, index = index),
          "Reference prior gradient", 1e-6)
  }
  if (!identical(eval_coef_prior(function(beta, p, spec) sum(beta), 1:3, pc, NULL,
                                 index), 6L)) {
    stop("Priors without a block index are not supported", call. = FALSE)
  }

  # Unbounded directions. Along a trade-off that leaves the fitted curve unchanged
  # (amplitude N up, intercept of the logistic argument down) the density in N must
  # fall faster than 1/N, and it must vanish for a step function and for no effect.
  amplitude <- 10^(3:6)
  along <- vapply(amplitude, function(a) {
    b <- c(0, -1, notLog(a), 2, -3 - log(a))
    ref_logdet(b, design) - log(dnotExp(b[3]))
  }, numeric(1))
  if (any(diff(along) / diff(log(amplitude)) > -1.5)) {
    stop("Reference prior does not control the amplitude", call. = FALSE)
  }
  step <- vapply(c(20, 40, 80, 160), function(k)
    ref_logdet(c(0, -1, 0.5, k, -0.05 * k), design), numeric(1))
  none <- vapply(c(-5, -10, -15), function(k)
    ref_logdet(c(0, -1, 0.5, 1, k), design), numeric(1))
  if (any(diff(step) > -1, na.rm = TRUE) || any(diff(none) > -1)) {
    stop("Reference prior does not control a step or a null effect", call. = FALSE)
  }

  # Where the Jacobian is not of full rank the density is zero, the gradient is not
  # finite, and a MAP start is moved to where the density is positive.
  flat <- c(0, -1, 0.5, 5000, -250)
  if (!identical(lp_ref(flat, pc, index), -Inf) || !all(is.nan(lq_ref(flat, pc, index)))) {
    stop("A singular Jacobian is not rejected", call. = FALSE)
  }
  start <- ref_start(c(2.5, flat, 0.3, 0, 0, 0), pc)
  moved <- start[2:6]
  if (!is.finite(lp_ref(moved, pc, index)) || !identical(moved[1:2], flat[1:2]) ||
      abs(moved[5] / moved[4] - flat[5] / flat[4]) > 1e-12 ||
      !identical(start[-(2:6)], c(2.5, 0.3, 0, 0, 0))) {
    stop("MAP starting value was not moved correctly", call. = FALSE)
  }
  if (!identical(ref_start(start, pc), start)) {
    stop("A usable MAP starting value was changed", call. = FALSE)
  }

  # Too few distinct covariate values to determine five coefficients.
  pc$h[[1]]$X[[1]][[1]]$z <- 0
  pc$h[[1]]$X[[2]][[1]]$z <- 0.4
  message_text <- tryCatch({ attach_ref_prior(pc); "" }, error = conditionMessage)
  if (!grepl("too few distinct covariate values", message_text, fixed = TRUE)) {
    stop("An uninformative benchmark design was accepted", call. = FALSE)
  }
  message("Reference prior checks passed")
})
