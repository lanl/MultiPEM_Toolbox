########################################################################
#                                                                      #
# Contract tests for extract_estimates.r. These pin the grouped, both- #
# scale extraction (extract_estimates for a point MLE/MAP vector,      #
# extract_samples for the posterior matrix) to the param_blocks layout #
# and the native_scale conversions: every block carries its $opt (raw  #
# optimization-scale) slice unchanged, its $native computed by the     #
# tag-appropriate helper (identity / exp / obs_err_native / coef_native #
# / FGSN exp-pos2 / theta0 transform), the blocks exactly tile the      #
# parameter vector, the Bayesian FGSN/A tail is dropped for an MLE-     #
# length vector but present for the posterior, and the event layout     #
# yields theta0+calp only. Guards the #63 extraction behavior that      #
# print_sumstats / predict consume.                                    #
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
  source(file.path(tdir, "transform.r"),         local = TRUE)   # notExp
  source(file.path(tdir, "param_blocks.r"),      local = TRUE)
  source(file.path(tdir, "native_scale.r"),      local = TRUE)
  source(file.path(tdir, "extract_estimates.r"), local = TRUE)

  fail <- 0L
  ck <- function(cond, msg) {
    if (isTRUE(cond)) cat("  PASS:", msg, "\n")
    else { cat("  FAIL:", msg, "\n"); fail <<- fail + 1L }
  }

  # ---- fixture faithful to prepro (mirrors test_param_blocks.r) -------------
  mkphen <- function(Rh, Th, pbeta, pbetat, pvc_1, pvc_2)
    list(Rh = Rh, Th = Th, pbeta = pbeta, pbetat = pbetat,
         ptbeta = sapply(pbetat, sum), pvc_1 = pvc_1, pvc_2 = pvc_2)
  totals <- function(pc) {
    pc$pbeta  <- sum(sapply(pc$h, function(h) sum(h$pbeta)))
    pc$ptbeta <- sum(sapply(pc$h, function(h) sum(unlist(h$pbetat))))
    pc$pvc_1  <- sum(sapply(pc$h, function(h) sum(h$pvc_1)))
    pc$pvc_2  <- sum(sapply(pc$h, function(h) sum(h$pvc_2)))
    eps <- sum(sapply(pc$h, function(h) h$Rh * (h$Rh + 1) / 2))
    pc$nmpars <- (if (isTRUE(pc$nev)) pc$ntheta0 else 0) + pc$ncalp +
                 pc$nsource + pc$pbeta + pc$ptbeta + pc$pvc_1 + pc$pvc_2 + eps
    pc$npars <- pc$nmpars + pc$p_fgsn + pc$p_A
    pc
  }

  pc <- list(H = 2, nev = TRUE, ntheta0 = 2, theta_names = c("W", "HOB"),
             ncalp = 1, cal_par_names = "logC2N", nsource = 3,
             eiv_sources = c("s1", "s2", "s3"), p_fgsn = 4, p_A = 0,
             notExp = notExp, itransform = FALSE, itheta0_bounds = NULL)
  pc$h <- list(mkphen(2, 2, c(2, 1), list(c(5, 0), c(5, 1)), c(1, 1), c(1, 0)),
               mkphen(1, 1, c(2), list(c(1)), c(1), c(1)))
  pc <- totals(pc)
  # optical-style common-beta reparametrization on phenomenology 1 (idx 1)
  pc$h[[1]]$beta_transform <- list(list(idx = 1L, sign = 1))

  # independent native-by-tag reference (uses the tested native_scale helpers;
  # this test pins the tag DISPATCH + structure, helper math is pinned in
  # test_native_scale.r). theta0/calp/eiv are identity in this fixture.
  nat_ref <- function(o, b) switch(b$group,
    vc_1  = exp(o), vc_2 = exp(o),
    eps   = obs_err_native(o, pc$h[[b$hh]]$Rh),
    beta  = coef_native(o, pc$h[[b$hh]]$beta_transform,  pc),
    betat = coef_native(o, pc$h[[b$hh]]$betat_transform, pc),
    fgsn  = { if (length(o) >= 2) o[2] <- exp(o[2]); o },
    o)

  # ---- point extraction (MLE-length vector: no Bayesian tail) ---------------
  set.seed(3); x <- rnorm(pc$nmpars)
  e <- extract_estimates(x, pc, "calibration")
  ck(identical(e$opt, x), "extract_estimates: $opt == input vector")
  allidx <- sort(unlist(lapply(e$blocks, function(b) b$idx)))
  ck(identical(allidx, seq_len(pc$nmpars)),
     "point blocks tile 1:nmpars (Bayesian FGSN tail dropped by length guard)")
  blk_ok <- TRUE
  for (b in e$blocks)
    if (!identical(b$opt, x[b$idx]) || !identical(b$native, nat_ref(x[b$idx], b)))
      blk_ok <- FALSE
  ck(blk_ok, "every block: $opt == raw slice, $native == tag-appropriate helper")
  nat <- x; for (b in e$blocks) nat[b$idx] <- b$native
  ck(identical(e$native, nat), "$native == per-block native reassembled")

  # ---- est_native accessor (the print_ss streamline's lookup, with fallback) -
  vb_e <- Filter(function(b) b$group == "vc_1", e$blocks)[[1]]
  ck(identical(est_native(e, "vc_1", vb_e$hh, vb_e$rr), vb_e$native),
     "est_native matches a per-(hh,rr) block by indices")
  tb_e <- Filter(function(b) b$group == "theta0", e$blocks)[[1]]
  ck(identical(est_native(e, "theta0"), tb_e$native),
     "est_native matches a single block (theta0) with default NA indices")
  ck(is.null(est_native(e, "no_such_group")) && is.null(est_native(NULL, "vc_1")),
     "est_native returns NULL for a missing group / NULL est (fallback trigger)")

  # ---- sample extraction (posterior matrix: FGSN tail present) --------------
  set.seed(4); M <- matrix(rnorm(5 * pc$npars), nrow = 5)
  s <- extract_samples(M, pc, "calibration")
  ck(identical(s$opt, M), "extract_samples: $opt == input matrix")
  sidx <- sort(unlist(lapply(s$blocks, function(b) b$idx)))
  ck(identical(sidx, seq_len(pc$npars)), "sample blocks tile 1:npars (incl FGSN tail)")
  vb <- Filter(function(b) b$group == "vc_1", s$blocks)[[1]]
  ck(identical(vb$native, exp(M[, vb$idx, drop = FALSE])),
     "samples vc_1 $native == column-wise exp")
  fb <- Filter(function(b) b$group == "fgsn", s$blocks)
  if (length(fb)) {
    fb <- fb[[1]]; ref <- M[, fb$idx, drop = FALSE]; ref[, 2] <- exp(ref[, 2])
    ck(identical(fb$native, ref), "samples fgsn $native: LambdaSq=exp, rest identity")
  }
  eb <- Filter(function(b) b$group == "eps", s$blocks)[[1]]
  ck(identical(unname(eb$native[1, ]),
               unname(obs_err_native(M[, eb$idx][1, ], pc$h[[eb$hh]]$Rh))),
     "samples eps $native row 1 == obs_err_native (row-wise)")
  ck(identical(est_native(s, "vc_1", vb$hh, vb$rr), vb$native),
     "est_native returns the posterior submatrix for a sample est")

  # ---- event layout: theta0 + calp only -------------------------------------
  xe <- rnorm(pc$ntheta0 + pc$ncalp)
  ee <- extract_estimates(xe, pc, "event")
  ck(identical(vapply(ee$blocks, function(b) b$group, character(1)),
               c("theta0", "calp")),
     "event layout blocks = [theta0, calp]")
  ck(identical(ee$opt, xe) && identical(ee$native, xe),
     "event theta0/calp native == opt (identity: no bounds/transform in fixture)")

  cat("\nextract_estimates contract failures:", fail, "\n")
  if (fail > 0L) stop("extract_estimates contract tests FAILED", call. = FALSE)
})
