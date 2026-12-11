########################################################################
#                                                                      #
# Helpers for post-processing scripts to read estimates directly from  #
# a saved analysis workspace (.RData), so figures draw on p_cal$est    #
# rather than manually-exported sample files.                          #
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

#' Load a saved analysis workspace and return its p_cal$est list, without
#' clobbering the caller's objects (loads into a throw-away environment).
#' Returns NULL if the file or p_cal$est is absent.
#' @param dir directory containing the saved workspace.
#' @param file workspace filename within dir (default ".RData").
load_results_est <- function(dir, file = ".RData") {
  f <- file.path(dir, file)
  if (!file.exists(f)) {
    warning("results workspace not found: ", f, call. = FALSE)
    return(NULL)
  }
  e <- new.env()
  load(f, envir = e)
  tryCatch(e$p_cal$est, error = function(z) NULL)
}

#' Convenience accessor: one estimate block (e.g. the event posterior samples)
#' from a saved analysis workspace, on the requested scale. Reuses est_native /
#' est_opt (extract_estimates.r), which the caller must have sourced. Returns
#' NULL when the workspace, the requested estimate, or the block is unavailable.
#' @param dir directory containing the saved workspace.
#' @param which estimate name within p_cal$est (e.g. "post_0","mle_0","post","mle").
#' @param group parameter block name (e.g. "theta0","beta","calp").
#' @param scale "native" (reporting scale, via est_native) or "opt" (optimization
#'   scale, via est_opt).
#' @param file workspace filename within dir (default ".RData").
est_from_results <- function(dir, which = "post_0", group = "theta0",
                             scale = c("native", "opt"), file = ".RData") {
  scale <- match.arg(scale)
  ES <- load_results_est(dir, file)
  if (is.null(ES)) return(NULL)
  est <- ES[[which]]
  if (is.null(est)) return(NULL)
  if (scale == "native") est_native(est, group) else est_opt(est, group)
}
