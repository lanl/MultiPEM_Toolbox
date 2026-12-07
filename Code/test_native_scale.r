########################################################################
#                                                                      #
# Unit/contract tests for native_scale.r. These pin the shared         #
# native-scale constructors (chol_factor / cov_from_chol / obs_err_    #
# native / vc_native) and the theta0 bound-Jacobian (theta0_bound_     #
# jacobian) to the exact inline math they replaced across the          #
# likelihood, gradient, prior, information and print_sumstats code, so #
# any future drift in one site is caught here.                         #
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
  source(file.path(tdir, "transform.r"),    local = TRUE)   # notExp / dnotExp
  source(file.path(tdir, "native_scale.r"), local = TRUE)

  fail <- 0L
  ck <- function(cond, msg) {
    if (isTRUE(cond)) cat("  PASS:", msg, "\n")
    else { cat("  FAIL:", msg, "\n"); fail <<- fail + 1L }
  }

  # ---- reference inlines: verbatim copies of the pre-refactor blocks --------
  # obs_err_cov closure from print_sumstats.r (native-scale var + correlations)
  obs_err_cov <- function(x, Rh) {
    L_h = diag(exp(x[1:Rh]), nrow = Rh); x = x[-(1:Rh)]
    if (Rh > 1) L_h[upper.tri(L_h)] = x
    Sigma_h = t(L_h) %*% L_h; varp = diag(Sigma_h)
    if (Rh > 1) {
      Sd_h = diag(1 / sqrt(varp)); Corr_h = Sd_h %*% Sigma_h %*% Sd_h
      return(c(varp, Corr_h[upper.tri(Corr_h)]))
    } else return(varp)
  }
  # obs-error Sigma construction from log_likelihood_cal.r (Matrix path)
  llcal_Sigma <- function(x, Rh) {
    L_h = Diagonal(Rh, exp(x[1:Rh])); x = x[-(1:Rh)]
    if (Rh > 1) { L_h[upper.tri(L_h)] = x[1:choose(Rh, 2)]; x = x[-(1:choose(Rh, 2))] }
    t(L_h) %*% L_h
  }
  # canonical dx_b bound-Jacobian inline (as it appeared in every evaluator)
  ref_dx_b <- function(x, pc, bounds = pc$itheta0_bounds) {
    d <- rep(1, pc$ntheta0)
    if (length(bounds[[1]]) > 0) d[bounds[[1]]] <- pc$dnotExp(x[bounds[[1]]])
    if (length(bounds[[2]]) > 0) d[bounds[[2]]] <- -pc$dnotExp(x[bounds[[2]]])
    if (length(bounds[[3]]) > 0) {
      tt <- pc$notExp(x[bounds[[3]]])
      d[bounds[[3]]] <- pc$dnotExp(x[bounds[[3]]]) * pc$theta0_range / (1 + tt)^2
    }
    d
  }

  # ---- native-scale covariance constructors --------------------------------
  set.seed(7)
  for (Rh in 1:4) {
    x <- rnorm(Rh + choose(Rh, 2))
    ck(isTRUE(all.equal(obs_err_native(x, Rh), obs_err_cov(x, Rh))),
       sprintf("obs_err_native == print_sumstats obs_err_cov (Rh=%d)", Rh))
    ck(isTRUE(all.equal(as.matrix(cov_from_chol(x, Rh, sparse = FALSE)),
                        as.matrix(llcal_Sigma(x, Rh)))),
       sprintf("cov_from_chol(base) == log_likelihood_cal Sigma (Rh=%d)", Rh))
    ck(isTRUE(all.equal(as.matrix(cov_from_chol(x, Rh, sparse = TRUE)),
                        as.matrix(llcal_Sigma(x, Rh)))),
       sprintf("cov_from_chol(sparse) == log_likelihood_cal Sigma (Rh=%d)", Rh))
    # chol_factor is the shared L_h factor reused in gradient eps blocks
    ck(isTRUE(all.equal(as.matrix(t(chol_factor(x, Rh, sparse = TRUE)) %*%
                                  chol_factor(x, Rh, sparse = TRUE)),
                        as.matrix(llcal_Sigma(x, Rh)))),
       sprintf("t(chol_factor) %%*%% chol_factor == Sigma (Rh=%d)", Rh))
  }
  v <- rnorm(5); ck(isTRUE(all.equal(vc_native(v), exp(v))), "vc_native == exp")

  # ---- theta0 bound-Jacobian: all bound types ------------------------------
  pc <- new.env()
  pc$notExp <- notExp; pc$dnotExp <- dnotExp; pc$ntheta0 <- 4L
  pc$itheta0_bounds <- list(1L, 2L, 3L)   # lower-only, upper-only, both; idx4 free
  pc$theta0_range <- 40
  x <- c(0.3, -0.7, 1.2, 0.5)
  ck(isTRUE(all.equal(theta0_bound_jacobian(x, pc), ref_dx_b(x, pc))),
     "theta0_bound_jacobian == inline dx_b (lower/upper/both + free)")

  pc2 <- new.env(); pc2$notExp <- notExp; pc2$dnotExp <- dnotExp; pc2$ntheta0 <- 2L
  pc2$itheta0_bounds <- list(integer(0), integer(0), c(1L, 2L)); pc2$theta0_range <- c(10, 160)
  x2 <- c(-0.4, 0.9)
  ck(isTRUE(all.equal(theta0_bound_jacobian(x2, pc2), ref_dx_b(x2, pc2))),
     "theta0_bound_jacobian == inline dx_b (both-bounds vector)")

  # unbounded -> identity (the common end-to-end gate case)
  pc3 <- new.env(); pc3$notExp <- notExp; pc3$dnotExp <- dnotExp; pc3$ntheta0 <- 3L
  pc3$itheta0_bounds <- list(integer(0), integer(0), integer(0))
  ck(isTRUE(all.equal(theta0_bound_jacobian(c(1, 2, 3), pc3), rep(1, 3))),
     "theta0_bound_jacobian == 1 (unbounded)")

  # explicit `bounds=` override (observed_information_0.r's t_cal path): the
  # helper must use the passed bounds, not pc$itheta0_bounds.
  tcal_bounds <- list(1L, integer(0), integer(0))
  ck(isTRUE(all.equal(theta0_bound_jacobian(x, pc, bounds = tcal_bounds),
                      ref_dx_b(x, pc, bounds = tcal_bounds))),
     "theta0_bound_jacobian honors explicit bounds= (t_cal override)")

  # ---- coefficient-transform native conversion (coef_native) ----------------
  # Reference inlines: the per-element notExp conversions print_sumstats applied,
  # gated on Phen == "Optical" / "Seismic" before the Option A spec replaced them.
  # identical() (not all.equal) asserts BIT equality -- sign in {1,-1} so
  # sign*notExp(y) must reproduce notExp(y) / -notExp(y) exactly.
  ref_opt_vec  <- function(b){ b[3] = notExp(b[3]); b[4] = notExp(b[4]); b }  # optical beta
  ref_seis_vec <- function(b){ b[3] = -notExp(b[3]); b }                      # seismic betat
  spec_o <- list(list(idx = 3L, sign = 1), list(idx = 4L, sign = 1))
  spec_s <- list(list(idx = 3L, sign = -1))
  pcn <- new.env(); pcn$notExp <- notExp
  set.seed(11); bv <- rnorm(5)
  ck(identical(coef_native(bv, spec_o, pcn), ref_opt_vec(bv)),
     "coef_native(vector, optical spec) == inline notExp(beta[3,4])")
  ck(identical(coef_native(bv, spec_s, pcn), ref_seis_vec(bv)),
     "coef_native(vector, seismic spec) == inline -notExp(betat[3])")
  ck(identical(coef_native(bv, NULL, pcn), bv), "coef_native(NULL spec) is identity")
  # matrix/columns mode (the posterior quantile path): columns are coefficients
  M <- matrix(rnorm(4 * 5), nrow = 4)                       # 4 draws x 5 coefs
  refMo <- M; refMo[,3] = notExp(refMo[,3]); refMo[,4] = notExp(refMo[,4])
  ck(identical(coef_native(M, spec_o, pcn), refMo),
     "coef_native(matrix, optical spec) == column-wise notExp")
  refMs <- M; refMs[,3] = -notExp(refMs[,3])
  ck(identical(coef_native(M, spec_s, pcn), refMs),
     "coef_native(matrix, seismic spec) == column-wise -notExp")
  ck(identical(coef_native(c(1, 2), spec_o, pcn), c(1, 2)),
     "coef_native skips out-of-range indices (short sub-vector untouched)")

  # ---- attach_coef_transform: forward-model-keyed registry -> per-phen spec --
  reg <- list(f_s = list(betat = list(list(idx = 3L, sign = -1))),
              f_o = list(beta  = list(list(idx = 3L, sign = 1),
                                      list(idx = 4L, sign = 1))))
  pca <- list(H = 3, h = list(list(f = c("f_s","f_s")), list(f = c("f_a","f_a")),
                              list(f = c("f_o","f_o"))))
  pca <- attach_coef_transform(pca, reg)
  ck(identical(pca$h[[1]]$betat_transform, reg$f_s$betat) &&
       is.null(pca$h[[1]]$beta_transform),
     "attach_coef_transform: f_s phenomenology -> betat_transform only")
  ck(is.null(pca$h[[2]]$beta_transform) && is.null(pca$h[[2]]$betat_transform),
     "attach_coef_transform: f_a phenomenology -> no transform")
  ck(identical(pca$h[[3]]$beta_transform, reg$f_o$beta) &&
       is.null(pca$h[[3]]$betat_transform),
     "attach_coef_transform: f_o phenomenology -> beta_transform only")

  cat("\nnative_scale contract failures:", fail, "\n")
  if (fail > 0L) stop("native_scale contract tests FAILED", call. = FALSE)
})
