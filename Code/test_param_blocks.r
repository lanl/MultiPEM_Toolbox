########################################################################
#                                                                      #
# Contract tests for the param_blocks.r layout oracle. These guard the #
# invariant that every parameter-vector layout re-derivation in the    #
# code base (make_param_labels / make_param_labels_0, make_opt, the     #
# left-to-right slicing in the likelihood / gradient / prior           #
# evaluators, the FGSN / variance-component-scale tail peeled in        #
# log_prior.r / glog_prior.r, and the p_A enumeration in calc_bayes*)   #
# stays in lock-step with param_blocks(). If any of those walkers drift #
# out of agreement with the oracle, a test here fails.                  #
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
  source(file.path(tdir, "param_blocks.r"), local = TRUE)
  source(file.path(tdir, "param_labels.r"), local = TRUE)
  source(file.path(tdir, "make_opt.r"),     local = TRUE)

  fail <- 0L
  ck <- function(cond, msg) {
    if (isTRUE(cond)) cat("  PASS:", msg, "\n")
    else { cat("  FAIL:", msg, "\n"); fail <<- fail + 1L }
  }

  # ---- fixtures faithful to prepro: each phenomenology carries BOTH pbetat
  # (per-emplacement list) and ptbeta (per-emplacement totals vector summed by
  # make_opt), plus per-response pvc_1 / pvc_2 counts. ----------------------
  mkphen <- function(Rh, Th, pbeta, pbetat, pvc_1, pvc_2) {
    list(Rh = Rh, Th = Th, pbeta = pbeta, pbetat = pbetat,
         ptbeta = sapply(pbetat, sum), pvc_1 = pvc_1, pvc_2 = pvc_2)
  }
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
  # independent re-implementation of the A (variance-component scale) count,
  # used to cross-check pb_vc_scale_cells() against a second enumeration.
  paf <- function(pc) {
    n <- 0L
    for (hh in 1:pc$H) {
      v1 <- pc$h[[hh]]$pvc_1; v2 <- pc$h[[hh]]$pvc_2
      for (rr in 1:pc$h[[hh]]$Rh)
        if ((pc$pvc_1 > 0 && !is.na(v1[rr]) && v1[rr] > 0) ||
            (pc$pvc_2 > 0 && !is.na(v2[rr]) && v2[rr] > 0)) n <- n + 1L
    }
    n
  }

  F1 <- list(H = 2, nev = TRUE, ntheta0 = 2, theta_names = c("W", "HOB"),
             ncalp = 1, cal_par_names = "logC2N", nsource = 3,
             eiv_sources = c("s1", "s2", "s3"), p_fgsn = 4, p_A = 0)
  F1$h <- list(mkphen(2, 2, c(2, 1), list(c(5, 0), c(5, 1)), c(1, 1), c(1, 0)),
               mkphen(1, 1, c(2), list(c(1)), c(1), c(1)))
  F1 <- totals(F1); F1$p_A <- paf(F1); F1 <- totals(F1)

  F2 <- list(H = 2, nev = FALSE, ntheta0 = 0, ncalp = 1,
             cal_par_names = "logC2N", nsource = 0, p_fgsn = 0, p_A = 0)
  F2$h <- F1$h; F2 <- totals(F2)

  F2b <- F2; F2b$p_fgsn <- 4; F2b <- totals(F2b); F2b$p_A <- paf(F2b); F2b <- totals(F2b)

  F3 <- list(H = 1, nev = TRUE, ntheta0 = 2, theta_names = c("W", "HOB"),
             ncalp = 1, cal_par_names = "logC2N", nsource = 0, p_fgsn = 0, p_A = 0)
  F3$h <- list(mkphen(1, 1, c(1), list(c(1)), c(1), c(1)))
  F3$nmpars <- 0; F3$npars <- 0

  # ---- calibration-layout contracts ---------------------------------------
  for (nm in c("F1", "F2", "F2b")) {
    pc <- get(nm)
    cat("==== ", nm, " (nmpars=", pc$nmpars, ", npars=", pc$npars, ") ====\n", sep = "")

    # (1) labels: pb_labels is a drop-in for make_param_labels
    ck(identical(pb_labels(pc), make_param_labels(pc)),
       "pb_labels == make_param_labels (default target)")
    ck(identical(pb_labels(pc, target = pc$nmpars),
                 make_param_labels(pc, target = pc$nmpars)),
       "labels match at target = nmpars")

    # (2) make_opt's left-to-right slicing == param_blocks idx ranges. This is
    #     the evaluator-slicing contract: the likelihood/gradient/prior
    #     evaluators consume the vector in exactly this order and these counts.
    set.seed(1); xfin <- rnorm(pc$nmpars); opt <- make_opt(xfin, pc)
    blk <- Filter(function(b) !isTRUE(b$bayes), param_blocks(pc, "calibration"))
    grab <- function(g) {
      bs <- Filter(function(b) b$group == g, blk)
      if (!length(bs)) return(NULL)
      unlist(lapply(bs, function(b) xfin[b$idx]), use.names = FALSE)
    }
    o2 <- list()
    if (isTRUE(pc$nev)) o2$theta0 <- grab("theta0")
    if (pc$ncalp > 0)  { v <- grab("calp");  names(v) <- pc$cal_par_names; o2$calp  <- v }
    if (pc$nsource > 0){ v <- grab("eiv");   names(v) <- pc$eiv_sources;   o2$w_eiv <- v }
    if (pc$pbeta > 0)  o2$beta  <- grab("beta")
    if (pc$ptbeta > 0) o2$tbeta <- grab("betat")
    if (pc$pvc_1 > 0)  o2$vc_1  <- grab("vc_1")
    if (pc$pvc_2 > 0)  o2$vc_2  <- grab("vc_2")
    o2$eps <- grab("eps")
    ck(isTRUE(all.equal(opt, o2)),
       "make_opt reconstruction from param_blocks idx (sequential-slice contract)")

    # (3) blocks exactly partition 1:npars (no gap, no overlap)
    allidx <- sort(unlist(lapply(param_blocks(pc, "calibration"), function(b) b$idx)))
    ck(identical(allidx, seq_len(pc$npars)), "block idx exactly tile 1:npars")

    # (4) nmpars == sum of non-Bayesian block sizes (prepro's nmpars formula)
    nm_sz <- sum(vapply(blk, function(b) length(b$idx), integer(1)))
    ck(identical(as.integer(nm_sz), as.integer(pc$nmpars)),
       "nmpars == sum of non-bayes block sizes")

    # (5) Bayesian-tail positions match the absolute-index peel in log_prior.r /
    #     glog_prior.r: FGSN = (nmpars+1):(nmpars+p_fgsn); A = last p_A.
    if (pc$p_fgsn > 0)
      ck(identical(pb_idx(pc, "fgsn"),
                   as.integer((pc$nmpars + 1):(pc$nmpars + pc$p_fgsn))),
         "pb_idx(fgsn) == log_prior/glog_prior FGSN tail peel")
    if (pc$p_A > 0)
      ck(identical(pb_idx(pc, "A"),
                   as.integer((pc$npars - pc$p_A + 1):pc$npars)),
         "pb_idx(A) == log_prior/glog_prior A tail peel")

    # (6) pb_vc_scale_cells() (the single p_A enumeration shared by param_blocks
    #     and calc_bayes*) agrees with the independent fixture count.
    ck(identical(length(pb_vc_scale_cells(pc)), as.integer(paf(pc))),
       "length(pb_vc_scale_cells) == independent p_A enumeration")
  }

  # ---- event-layout contracts ----------------------------------------------
  cat("==== F3 (event layout) ====\n")
  tgt <- F3$ntheta0 + F3$ncalp
  ck(identical(pb_labels(F3, target = tgt, layout = "event"),
               make_param_labels_0(F3, target = tgt)),
     "pb_labels(event) == make_param_labels_0")
  ck(identical(pb_labels(F3, layout = "event"), make_param_labels_0(F3)),
     "event default-target match")
  ck(identical(sapply(param_blocks(F3, "event"), function(b) b$group),
               c("theta0", "calp")),
     "event blocks = [theta0, calp]")
  ck(identical(pb_idx(F3, "theta0", "event"), as.integer(1:F3$ntheta0)),
     "pb_idx(theta0, event) == leading 1:ntheta0 (observed_information_0 slice)")

  cat("\nparam_blocks contract failures:", fail, "\n")
  if (fail > 0L) stop("param_blocks contract tests FAILED", call. = FALSE)
})
