########################################################################
# param_labels.r
#
# Human-readable labels for every column of the MultiPEM parameter vector (the
# columns of the posterior-sample matrix `mpi`, equivalently the rows/cols of the
# MLE/MAP information matrix) -- e.g. "Phen 1 | Emplacement 2 | Response 1 | coef 3"
# -- so the convergence (R-hat/ESS) and conditioning reports can point at the
# exact parameter(s) affected instead of a bare coordinate number.
#
# make_param_labels() / make_param_labels_0() are now THIN WRAPPERS over
# pb_labels() in param_blocks.r. param_blocks.r is THE single source of truth for
# the parameter-vector block order and labels; this file no longer re-derives the
# order by hand (that hand-synced duplication with print_sumstats/make_opt is
# removed). param_blocks.r must be sourced before this file (the calc_* drivers
# source it immediately prior).
#
# Still PURE and non-erroring: pb_labels pads/truncates to the requested length
# and never errors, so callers always get a usable, correctly-sized vector.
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

#' Column labels for the calibration/joint parameter vector.
#' @param pc the p_cal environment/list (post-preprocessing; Bayesian fields optional)
#' @param target desired length; defaults to npars (if the Bayesian padding is
#'        present) else nmpars. Pass explicitly to force a length.
#' @return character vector of labels, length == target.
make_param_labels <- function(pc, target = NULL) {
  pb_labels(pc, target = target, layout = "calibration")
}

#' New-event layout variant (print_sumstats_0.r ordering: theta0 then calp).
make_param_labels_0 <- function(pc, target = NULL) {
  pb_labels(pc, target = target, layout = "event")
}
