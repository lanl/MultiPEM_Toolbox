########################################################################
# param_blocks.r
#
# THE canonical description of the MultiPEM parameter vector's block layout.
# One ordered list of "blocks", each naming a contiguous segment of the flat
# parameter vector (the columns of the posterior-sample matrix `mpi`, equivalently
# the rows/cols of the MLE/MAP information matrix) together with:
#   - group  : machine tag ("theta0","calp","eiv","beta","betat","vc_1","vc_2",
#              "eps","fgsn","A")
#   - hh/rr/tt: phenomenology / response / emplacement indices (NA when N/A)
#   - idx    : the integer positions this block occupies in the flat vector
#   - labels : one human-readable label per position (identical text to the
#              strings make_param_labels() produces)
#   - native : how this block maps to native scale ("identity","theta0","exp",
#              "chol_cov","beta","betat","fgsn") -- consumed by native_scale.r /
#              extract_estimates.r
#   - bayes  : TRUE for the Bayesian-only tail (FGSN, A) that lives beyond nmpars
#
# This is the SINGLE SOURCE OF TRUTH for the block order that was previously
# re-derived by hand in make_opt.r, param_labels.r, nuts_diagnostics.r, the
# nmpars formula in prepro*.r, the offset slicing in observed_information_*.r,
# print_sumstats*.r, and the likelihood/prior/driver walkers. Every such consumer
# reads index ranges / labels / native tags from here instead of re-deriving them.
#
# The walk reproduces EXACTLY the order of make_opt() and make_param_labels()
# (calibration layout) and make_param_labels_0() (event layout):
#   calibration: [theta0 if nev] [calp] [EIV] [common beta] [emplacement betat]
#                [source vc_1] [path vc_2] [obs-error cov] | [FGSN] [A]
#   event      : [theta0] [calp]
#
# PURE: no printing, no side effects, never errors (missing/short fields degrade
# gracefully, mirroring param_labels.r's guard philosophy).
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

# Field accessor that works whether pc is an environment or a plain list.
.pb_get <- function(pc, name) {
  if (is.environment(pc)) {
    if (exists(name, where = pc, inherits = FALSE)) get(name, envir = pc) else NULL
  } else {
    pc[[name]]
  }
}

# Safe integer field or 0 when unset/NULL.
.pb_int <- function(pc, name) {
  v <- .pb_get(pc, name)
  if (is.null(v) || !length(v)) 0L else as.integer(v)
}

# Pad/truncate a label vector to exactly `target`, filling shortfall with
# generic "paramK" (matches param_labels.r::.pl_fit so callers stay drop-in).
.pb_fit <- function(labels, target) {
  n <- length(labels)
  if (n == target) return(labels)
  if (n > target)  return(labels[seq_len(target)])
  c(labels, paste0("param", (n + 1):target))
}

#' Ordered (phenomenology, response) cells that carry a variance-component prior
#' scale A: one per (hh, rr) where a source (pvc_1) OR path (pvc_2) variance
#' component is present. THE single enumeration behind p_A -- consumed by
#' param_blocks()'s A-block emission and by calc_bayes_cal/calc_bayes's p_A count,
#' and matched by the iA increments in log_prior.r / glog_prior.r. Returns a list
#' of named c(hh=, rr=) integer pairs (empty when no VC is present).
pb_vc_scale_cells <- function(pc) {
  H <- .pb_int(pc, "H")
  pvc1_on <- .pb_int(pc, "pvc_1") > 0
  pvc2_on <- .pb_int(pc, "pvc_2") > 0
  cells <- vector("list", 0L)
  for (hh in seq_len(H)) {
    v1 <- pc$h[[hh]]$pvc_1; v2 <- pc$h[[hh]]$pvc_2
    Rh <- .pb_int(pc$h[[hh]], "Rh")
    for (rr in seq_len(Rh)) {
      on1 <- pvc1_on && !is.null(v1) && !is.na(v1[rr]) && v1[rr] > 0
      on2 <- pvc2_on && !is.null(v2) && !is.na(v2[rr]) && v2[rr] > 0
      if (on1 || on2) cells[[length(cells) + 1L]] <- c(hh = hh, rr = rr)
    }
  }
  cells
}

#' Canonical ordered block layout of the parameter vector.
#' @param pc the p_cal environment/list (post-preprocessing; Bayesian fields optional)
#' @param layout "calibration" (default; make_opt / make_param_labels ordering) or
#'        "event" (make_param_labels_0 ordering: theta0 then calp only).
#' @return a list of blocks (see file header). Concatenating `labels` over the
#'   returned blocks reproduces make_param_labels()/make_param_labels_0() exactly
#'   (before the final pad/truncate), and the `idx` ranges reproduce the
#'   left-to-right slicing of make_opt()/print_sumstats().
param_blocks <- function(pc, layout = c("calibration", "event")) {
  layout <- match.arg(layout)

  blocks <- vector("list", 0L)
  cursor <- 0L
  emit <- function(group, n, labels, native, hh = NA_integer_,
                   rr = NA_integer_, tt = NA_integer_, bayes = FALSE) {
    if (is.null(n) || is.na(n) || n <= 0) return(invisible())
    n <- as.integer(n)
    idx <- cursor + seq_len(n)
    cursor <<- cursor + n
    blocks[[length(blocks) + 1L]] <<- list(
      group = group, hh = hh, rr = rr, tt = tt,
      idx = idx, labels = labels, native = native, bayes = bayes)
    invisible()
  }

  H       <- .pb_int(pc, "H")
  ncalp   <- .pb_int(pc, "ncalp")
  nsrc    <- .pb_int(pc, "nsource")
  nev     <- isTRUE(.pb_get(pc, "nev"))
  ntheta0 <- .pb_int(pc, "ntheta0")

  # ---- [new-event theta0] -------------------------------------------------
  # calibration layout emits theta0 only when nev; event layout always leads
  # with theta0.
  if ((layout == "event" || nev) && ntheta0 > 0) {
    nm <- .pb_get(pc, "theta_names")
    nm <- if (!is.null(nm) && length(nm) == ntheta0) nm else paste0("theta0_", seq_len(ntheta0))
    emit("theta0", ntheta0, paste0("NewEvent | ", nm), "theta0")
  }

  # ---- [calibration inference parameters] ---------------------------------
  if (ncalp > 0) {
    nm <- .pb_get(pc, "cal_par_names")
    nm <- if (!is.null(nm) && length(nm) == ncalp) nm else paste0("calp_", seq_len(ncalp))
    emit("calp", ncalp, paste0("CalParam | ", nm), "identity")
  }

  # Event layout stops after theta0 + calp (no model blocks of its own).
  if (layout == "event") return(blocks)

  # ---- [errors-in-variables source yields] --------------------------------
  if (nsrc > 0) {
    nm <- .pb_get(pc, "eiv_sources")
    nm <- if (!is.null(nm) && length(nm) == nsrc) nm else seq_len(nsrc)
    emit("eiv", nsrc, paste0("EIV yield | source ", nm), "identity")
  }

  # ---- [common coefficients]  per phenomenology, per response -------------
  for (hh in seq_len(H)) {
    pb <- pc$h[[hh]]$pbeta
    if (!is.null(pb)) for (rr in seq_along(pb)) {
      if (!is.na(pb[rr]) && pb[rr] > 0)
        emit("beta", pb[rr],
             sprintf("Phen %d | Common coef | Response %d | coef %d", hh, rr, seq_len(pb[rr])),
             "beta", hh = hh, rr = rr)
    }
  }

  # ---- [emplacement-condition coefficients]  phen x emplacement x response -
  for (hh in seq_len(H)) {
    pbt <- pc$h[[hh]]$pbetat
    Th  <- .pb_int(pc$h[[hh]], "Th")
    Rh  <- .pb_int(pc$h[[hh]], "Rh")
    if (!is.null(pbt) && Th > 0) for (tt in seq_len(Th)) {
      ptt <- pbt[[tt]]
      if (!is.null(ptt)) for (rr in seq_len(Rh)) {
        if (!is.na(ptt[rr]) && ptt[rr] > 0)
          emit("betat", ptt[rr],
               sprintf("Phen %d | Emplacement %d | Response %d | coef %d", hh, tt, rr, seq_len(ptt[rr])),
               "betat", hh = hh, rr = rr, tt = tt)
      }
    }
  }

  # ---- [source variance components] ---------------------------------------
  for (hh in seq_len(H)) {
    v <- pc$h[[hh]]$pvc_1
    if (!is.null(v)) for (rr in seq_along(v)) {
      if (!is.na(v[rr]) && v[rr] > 0)
        emit("vc_1", v[rr],
             sprintf("Phen %d | Source variance | Response %d | comp %d", hh, rr, seq_len(v[rr])),
             "exp", hh = hh, rr = rr)
    }
  }

  # ---- [path variance components] -----------------------------------------
  for (hh in seq_len(H)) {
    v <- pc$h[[hh]]$pvc_2
    if (!is.null(v)) for (rr in seq_along(v)) {
      if (!is.na(v[rr]) && v[rr] > 0)
        emit("vc_2", v[rr],
             sprintf("Phen %d | Path variance | Response %d | comp %d", hh, rr, seq_len(v[rr])),
             "exp", hh = hh, rr = rr)
    }
  }

  # ---- [observational error covariance]  Rh*(Rh+1)/2 per phenomenology -----
  for (hh in seq_len(H)) {
    Rh <- .pb_int(pc$h[[hh]], "Rh")
    if (Rh > 0) {
      ncpar <- Rh * (Rh + 1) / 2
      emit("eps", ncpar,
           sprintf("Phen %d | Obs-error cov | param %d", hh, seq_len(ncpar)),
           "chol_cov", hh = hh)
    }
  }

  # ---- [FGSN EIV-prior parameters]  (Bayesian-only tail) ------------------
  p_fgsn <- .pb_int(pc, "p_fgsn")
  if (p_fgsn > 0) {
    fl <- character(0)
    if (p_fgsn >= 1) fl <- c(fl, "FGSN prior | Alpha")
    if (p_fgsn >= 2) fl <- c(fl, "FGSN prior | LambdaSq")
    if (p_fgsn > 2)  fl <- c(fl, paste0("FGSN prior | Omega ", seq_len(p_fgsn - 2)))
    emit("fgsn", p_fgsn, fl, "fgsn", bayes = TRUE)
  }

  # ---- [variance-component prior scale A]  (Bayesian-only tail) -----------
  # One scale per (phenomenology, response) carrying a source or path variance
  # component; the cell enumeration lives in pb_vc_scale_cells() -- the single
  # definition shared with calc_bayes_cal/calc_bayes's p_A count. The p_A gate
  # encodes the deck's "A varies" choice (A is absent from the MLE-only layout).
  if (.pb_int(pc, "p_A") > 0) {
    for (cell in pb_vc_scale_cells(pc))
      emit("A", 1L,
           sprintf("Phen %d | VC prior scale | Response %d", cell[["hh"]], cell[["rr"]]),
           "exp", hh = cell[["hh"]], rr = cell[["rr"]], bayes = TRUE)
  }

  blocks
}

#' Concatenated integer index positions of all blocks whose `group` matches, in
#' block order. Convenience for sub-block extraction (e.g. the calp/theta0
#' sub-matrices in observed_information_*.r). Returns integer(0) if none.
pb_idx <- function(pc, group, layout = c("calibration", "event")) {
  layout <- match.arg(layout)
  bs <- Filter(function(b) b$group == group, param_blocks(pc, layout))
  if (!length(bs)) return(integer(0))
  unlist(lapply(bs, function(b) b$idx), use.names = FALSE)
}

#' Coordinate->block map keyed by group tag, in block order: each named entry is
#' the integer index vector for that group. `collapse_model=TRUE` merges every
#' non-Bayesian block into a single "model" entry (the coarse model/FGSN/A
#' partition used for NUTS divergence attribution).
pb_index_map <- function(pc, layout = c("calibration", "event"),
                         collapse_model = FALSE) {
  layout <- match.arg(layout)
  bl <- param_blocks(pc, layout)
  if (!length(bl)) return(list())
  if (collapse_model) {
    model <- unlist(lapply(Filter(function(b) !isTRUE(b$bayes), bl),
                           function(b) b$idx), use.names = FALSE)
    out <- list()
    if (length(model)) out[["model"]] <- model
    for (g in c("fgsn", "A")) {
      ix <- unlist(lapply(Filter(function(b) b$group == g, bl),
                          function(b) b$idx), use.names = FALSE)
      if (length(ix)) out[[g]] <- ix
    }
    return(out)
  }
  map <- list()
  for (b in bl) map[[b$group]] <- c(map[[b$group]], b$idx)
  map
}

#' Concatenate the block labels into the full label vector, padded/truncated to
#' `target`. Drop-in reproduction of make_param_labels / make_param_labels_0.
pb_labels <- function(pc, target = NULL, layout = c("calibration", "event")) {
  layout <- match.arg(layout)
  npars  <- .pb_int(pc, "npars")
  nmpars <- .pb_int(pc, "nmpars")
  ntheta0 <- .pb_int(pc, "ntheta0"); ncalp <- .pb_int(pc, "ncalp")
  if (is.null(target)) {
    target <- if (npars > 0) npars else if (nmpars > 0) nmpars else
              if (layout == "event") ntheta0 + ncalp else 0L
  }
  if (target <= 0) return(character(0))
  lab <- unlist(lapply(param_blocks(pc, layout), function(b) b$labels), use.names = FALSE)
  if (is.null(lab)) lab <- character(0)
  .pb_fit(lab, target)
}
