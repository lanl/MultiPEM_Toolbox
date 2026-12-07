# Complete (joint) post-detonation smoke test.
#
# The runfile/bayes/imputation smokes all run the two-stage workflow
# (runMPEM.r calibration + runMPEM_0.r event), which exercises calc_mle_cal.r
# and calc_mle_0.r / calc_bayes_0.r. The COMPLETE analysis -- a single-stage
# deck with nev = TRUE that estimates the new-event parameters jointly with the
# calibration parameters -- drives calc_mle.r and calc_bayes.r instead, a path
# no other suite reaches. This helper runs such a deck (fast MLE + a short
# Bayesian chain) and asserts the joint estimate objects.
#
# Shares patch_runfile_setting / run_batch_checked / load_workspace /
# assert_finite_sample / assert_gradient with the two-stage Bayesian smoke.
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

run_complete_smoke <- function(case_dir, label)
{
  script <- file.path(case_dir, "runMPEM.r")
  if (!file.exists(script)) {
    stop(sprintf("%s is missing runMPEM.r", label), call. = FALSE)
  }
  if (file.exists(file.path(case_dir, "runMPEM_0.r"))) {
    stop(sprintf("%s has a runMPEM_0.r; a complete deck must be single-stage",
                 label), call. = FALSE)
  }
  if (!any(grepl("^[[:space:]]*set.seed\\(", readLines(script, warn = FALSE)))) {
    stop(sprintf("%s complete smoke runfile must set a deterministic seed",
                 label), call. = FALSE)
  }

  # Fast MLE and a short Bayesian chain (single-stage: patch runMPEM.r only).
  patch_runfile_setting(script, "nstart", "1")
  patch_runfile_setting(script, "ncores_mle", "1")
  patch_runfile_setting(script, "mle_grad_ck", "FALSE")
  patch_runfile_setting(script, "iBayes", "TRUE")
  patch_runfile_setting(script, "nburn", "20")
  patch_runfile_setting(script, "nmcmc", "40")
  patch_runfile_setting(script, "nthin", "2")
  patch_runfile_setting(script, "ncores_map", "1")
  patch_runfile_setting(script, "ncores_mc", "1")
  patch_runfile_setting(script, "prior_grad_ck", "FALSE")
  patch_runfile_setting(script, "post_grad_ck", "FALSE")

  old <- setwd(case_dir)
  on.exit(setwd(old), add = TRUE)
  unlink(c(".RData", "opt.RData", "complete.out"), force = TRUE)

  run_batch_checked("runMPEM.r", "complete.out", restore = FALSE)
  if (!file.exists(".RData") || !file.exists("opt.RData")) {
    stop(sprintf("%s complete analysis outputs are incomplete", label),
         call. = FALSE)
  }
  joint <- load_workspace(".RData")

  # This must be the joint/complete driver path: new-event parameters estimated
  # jointly with the calibration parameters, so there is no separate stage-2
  # est$mle_0 -- everything is carried on est$mle / est$map / est$post.
  if (!isTRUE(joint$nev)) {
    stop(sprintf("%s did not run as a complete (nev) analysis", label),
         call. = FALSE)
  }
  if (is.null(joint$ntheta0) || joint$ntheta0 < 1L) {
    stop(sprintf("%s has no new-event parameters in the joint estimate", label),
         call. = FALSE)
  }

  # Joint MLE on the optimization scale, with its co-located asymptotic
  # covariance (info_ll_0 -> list carrying II_nev_it for the joint nev run).
  if (is.null(joint$est$mle$opt) || !all(is.finite(joint$est$mle$opt))) {
    stop(sprintf("%s joint MLE (est$mle$opt) is missing or non-finite", label),
         call. = FALSE)
  }
  if (is.null(joint$est$mle$native) || !all(is.finite(joint$est$mle$native))) {
    stop(sprintf("%s joint MLE native scale is missing or non-finite", label),
         call. = FALSE)
  }
  uq <- joint$est$mle$uq
  if (is.null(uq) || is.null(uq$acov_0) || is.null(uq$II_nev)) {
    stop(sprintf("%s joint MLE has no new-event asymptotic covariance (uq$acov_0/II_nev)",
                 label), call. = FALSE)
  }
  if (!all(is.finite(as.numeric(as.matrix(uq$acov_0))))) {
    stop(sprintf("%s joint new-event covariance (acov_0) is non-finite", label),
         call. = FALSE)
  }
  variances <- diag(as.matrix(uq$II_nev))
  if (any(!is.finite(variances)) || any(variances < 0)) {
    stop(sprintf("%s joint information matrix (II_nev) has invalid variances",
                 label), call. = FALSE)
  }

  # Joint MAP and joint posterior from calc_bayes.r.
  if (is.null(joint$est$map$opt) || !all(is.finite(joint$est$map$opt))) {
    stop(sprintf("%s joint MAP (est$map$opt) is missing or non-finite", label),
         call. = FALSE)
  }
  assert_finite_sample(joint$est$post$opt, paste(label, "joint posterior"))

  # Analytic vs numerical gradient consistency on the joint objectives. These
  # are the calc_mle.r (ll_cal/gll_cal over the full joint vector) and
  # calc_bayes.r (lpost_full/glpost_full) code paths, checked here for the only
  # time in the suite.
  assert_gradient(
    paste(label, "joint likelihood gradient"),
    joint$ll_cal, joint$gll_cal, joint$est$mle$opt, joint
  )
  assert_gradient(
    paste(label, "joint posterior gradient"),
    joint$lpost_full, joint$glpost_full, joint$est$map$opt, joint
  )

  message(sprintf("%s complete (joint MLE + Bayesian) workflow passed", label))
  invisible(TRUE)
}
