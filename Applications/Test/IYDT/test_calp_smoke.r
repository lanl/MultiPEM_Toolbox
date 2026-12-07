# Calibration-parameter (calp) smoke test.
#
# No other suite runs with calp = TRUE: every runfile/bayes/summary fixture is a
# calp = FALSE analysis (ncalp == 0), so the calp-specific branches of
# calc_mle_cal.r (the global-parameter MLE, its co-located II_calp asymptotic
# covariance, and the "calp" block of the grouped estimate) are never exercised.
# This helper runs a calp = TRUE seismic calibration deck (C2N inferred as a
# global forward-model parameter) with a fast single-start MLE and asserts the
# calp estimate objects.
#
# Shares patch_runfile_setting / run_batch_checked / load_workspace /
# assert_gradient with the two-stage Bayesian smoke.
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

run_calp_smoke <- function(case_dir, label)
{
  script <- file.path(case_dir, "runMPEM.r")
  if (!file.exists(script)) {
    stop(sprintf("%s is missing runMPEM.r", label), call. = FALSE)
  }
  if (!any(grepl("^[[:space:]]*set.seed\\(", readLines(script, warn = FALSE)))) {
    stop(sprintf("%s calp smoke runfile must set a deterministic seed", label),
         call. = FALSE)
  }
  # No Bayesian stage (the calp MLE path is the target). A few optimization
  # starts guard against the weakly-identified seismic emplacement sigmoid
  # coefficients (betat coef 4/5) landing on a near-singular ridge where the
  # adjusted calp information is not positive definite (II_calp would then not be
  # produced); the starts run in parallel so wall-clock stays near a single start.
  patch_runfile_setting(script, "nstart", "3")
  patch_runfile_setting(script, "ncores_mle", "3")
  patch_runfile_setting(script, "mle_grad_ck", "FALSE")
  patch_runfile_setting(script, "iBayes", "FALSE")

  old <- setwd(case_dir)
  on.exit(setwd(old), add = TRUE)
  unlink(c(".RData", "opt.RData", "calp.out"), force = TRUE)

  run_batch_checked("runMPEM.r", "calp.out", restore = FALSE)
  if (!file.exists(".RData") || !file.exists("opt.RData")) {
    stop(sprintf("%s calp calibration outputs are incomplete", label),
         call. = FALSE)
  }
  cal <- load_workspace(".RData")

  # calp must be active: at least one global calibration inference parameter.
  if (is.null(cal$ncalp) || cal$ncalp < 1L) {
    stop(sprintf("%s did not infer any calibration parameters (ncalp)", label),
         call. = FALSE)
  }
  if (is.null(cal$est$mle$opt) || !all(is.finite(cal$est$mle$opt))) {
    stop(sprintf("%s calibration MLE (est$mle$opt) is missing or non-finite",
                 label), call. = FALSE)
  }
  if (is.null(cal$est$mle$native) || !all(is.finite(cal$est$mle$native))) {
    stop(sprintf("%s calibration MLE native scale is missing or non-finite",
                 label), call. = FALSE)
  }
  if (is.null(cal$est$mle$blocks)) {
    stop(sprintf("%s grouped estimate has no block index", label), call. = FALSE)
  }

  # calp-specific asymptotic covariance of the global forward-model parameters,
  # adjusted for estimation of the signature forward-model parameters.
  uq <- cal$est$mle$uq
  if (is.null(uq) || is.null(uq$II_calp)) {
    stop(sprintf("%s calibration MLE has no calp covariance (uq$II_calp)", label),
         call. = FALSE)
  }
  variances <- diag(as.matrix(uq$II_calp))
  if (length(variances) != cal$ncalp) {
    stop(sprintf("%s II_calp dimension does not match ncalp", label),
         call. = FALSE)
  }
  if (any(!is.finite(variances)) || any(variances < 0)) {
    stop(sprintf("%s calp covariance has invalid variances", label),
         call. = FALSE)
  }

  # Analytic vs numerical gradient of the calibration likelihood with the global
  # C2N parameter active -- the calp-enabled calc_mle_cal objective/gradient. The
  # looser 5e-5 tolerance (as in the EIV smoke) accommodates the finite-difference
  # error from the notExp reparametrization of the global C2N coefficient.
  assert_gradient(
    paste(label, "calp likelihood gradient"),
    cal$ll_cal, cal$gll_cal, cal$est$mle$opt, cal, atol = 5e-5, rtol = 5e-5
  )

  message(sprintf("%s calp (global-parameter) MLE workflow passed", label))
  invisible(TRUE)
}
