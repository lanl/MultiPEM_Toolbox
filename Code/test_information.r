local({
  if (!requireNamespace("Matrix", quietly = TRUE) ||
      !requireNamespace("numDeriv", quietly = TRUE)) {
    stop("Matrix and numDeriv are required for information-matrix tests",
         call. = FALSE)
  }
  suppressPackageStartupMessages(library(Matrix))
  source(file.path(tdir, "tryCatch.W.E.r"), local = TRUE)
  source(file.path(tdir, "transform.r"), local = TRUE)
  source(file.path(tdir, "native_scale.r"), local = TRUE)   # theta0_bound_jacobian (used by obs_info_0)
  source(file.path(tdir, "observed_information_cal.r"), local = TRUE)
  source(file.path(tdir, "observed_information_0.r"), local = TRUE)

  target <- c(0.4, -1.1, 0.7)
  precision <- matrix(
    c(3.0, 0.4, -0.2,
      0.4, 2.2, 0.3,
     -0.2, 0.3, 1.6),
    nrow = 3L, byrow = TRUE
  )
  log_likelihood <- function(value) {
    delta <- value - target
    -0.5 * drop(crossprod(delta, precision %*% delta))
  }
  hessian <- numDeriv::hessian(log_likelihood, target)
  if (max(abs(hessian + precision)) > 1e-7) {
    stop("Numerical Hessian does not match the Gaussian information matrix",
         call. = FALSE)
  }
  optimizer <- list(par = target, hessian = hessian)
  expected_covariance <- solve(precision)

  calibration <- new.env(parent = emptyenv())
  calibration$ncalp <- 3L
  calibration$tryCatch.W.E <- tryCatch.W.E
  calibration_result <- obs_info_cal(calibration, optimizer, imle = TRUE)
  if (!identical(calibration_result$acov_cal, 1) ||
      max(abs(as.matrix(calibration_result$II_calp) -
              expected_covariance)) > 1e-7) {
    stop("Calibration observed-information covariance is incorrect",
         call. = FALSE)
  }
  calibration <- obs_info_cal(calibration, optimizer, imle = FALSE)
  if (max(abs(as.matrix(calibration$IHess) - expected_covariance)) > 1e-7) {
    stop("Calibration posterior proposal covariance is incorrect",
         call. = FALSE)
  }

  event <- new.env(parent = emptyenv())
  event$ntheta0 <- 2L
  event$ncalp <- 1L
  event$opt_B <- FALSE
  event$itheta0_bounds <- rep(list(integer()), 3L)
  event$tryCatch.W.E <- tryCatch.W.E
  event_result <- obs_info_0(event, optimizer, imle = TRUE)
  if (!identical(event_result$acov_0, 1) ||
      !identical(event_result$acov_cal, 1) ||
      max(abs(as.matrix(event_result$II_nev_it) -
              expected_covariance[1:2, 1:2])) > 1e-7 ||
      max(abs(as.matrix(event_result$II_nev) -
              expected_covariance[1:2, 1:2])) > 1e-7 ||
      max(abs(as.matrix(event_result$II_calp) -
              expected_covariance[3, 3, drop = FALSE])) > 1e-7) {
    stop("Event observed-information covariance blocks are incorrect",
         call. = FALSE)
  }
  event <- obs_info_0(event, optimizer, imle = FALSE)
  if (max(abs(as.matrix(event$IHess) - expected_covariance)) > 1e-7) {
    stop("Event posterior proposal covariance is incorrect", call. = FALSE)
  }

  bounded_precision <- matrix(
    c(3.4, 0.2, 0.1, -0.1,
      0.2, 2.8, -0.2, 0.3,
      0.1, -0.2, 2.5, 0.2,
     -0.1, 0.3, 0.2, 1.9),
    nrow = 4L, byrow = TRUE
  )
  bounded <- new.env(parent = emptyenv())
  bounded$ntheta0 <- 3L
  bounded$ncalp <- 1L
  bounded$opt_B <- TRUE
  bounded$itheta0_bounds <- list(1L, 2L, 3L)
  bounded$theta0_bounds <- matrix(
    c(1, Inf, -Inf, 5, 2, 10), nrow = 3L, byrow = TRUE
  )
  bounded$theta0_range <- 8
  bounded$notExp <- notExp
  bounded$dnotExp <- dnotExp
  bounded$notLog <- notLog
  bounded$inv_transform <- inv_transform
  bounded$tryCatch.W.E <- tryCatch.W.E
  bounded_coordinates <- c(0.2, -0.3, 0.4)
  bounded_physical <- c(
    bounded$theta0_bounds[1L, 1L] + notExp(bounded_coordinates[1L]),
    bounded$theta0_bounds[2L, 2L] - notExp(bounded_coordinates[2L]),
    bounded$theta0_bounds[3L, 1L] +
      bounded$theta0_range /
      (1 + 1 / notExp(bounded_coordinates[3L]))
  )
  bounded_optimizer <- list(
    par = c(bounded_physical, 0.7), hessian = -bounded_precision
  )
  bounded_tcal <- as.list(bounded)
  bounded_jacobian <- diag(4L)
  bounded_jacobian[1L, 1L] <- dnotExp(bounded_coordinates[1L])
  bounded_jacobian[2L, 2L] <- -dnotExp(bounded_coordinates[2L])
  bounded_tau <- notExp(bounded_coordinates[3L])
  bounded_jacobian[3L, 3L] <-
    dnotExp(bounded_coordinates[3L]) * bounded$theta0_range /
    (1 + bounded_tau)^2
  bounded_expected <- solve(
    t(bounded_jacobian) %*% bounded_precision %*% bounded_jacobian
  )
  bounded_result <- obs_info_0(
    bounded, bounded_optimizer, imle = FALSE, t_cal = bounded_tcal
  )
  if (max(abs(as.matrix(bounded_result$IHess) - bounded_expected)) > 1e-7) {
    stop("Bounded event proposal covariance missed a chain-rule branch",
         call. = FALSE)
  }

  transformed <- new.env(parent = emptyenv())
  transformed$ntheta0 <- 3L
  transformed$ncalp <- 1L
  transformed$opt_B <- FALSE
  transformed$itransform <- TRUE
  transformed$itheta0_bounds <- list(1L, 2L, 3L)
  transformed$theta0_range <- 8
  transformed$notExp <- notExp
  transformed$dnotExp <- dnotExp
  transformed$tryCatch.W.E <- tryCatch.W.E
  user_jacobian <- diag(c(1.2, 0.8, 1.5))
  transformed$j_tau <- function(x, pc) user_jacobian
  transformed$tau <- function(x, pc) drop(user_jacobian %*% x)
  transformed_optimizer <- list(
    par = c(0.15, -0.25, 0.35, -0.4), hessian = -bounded_precision
  )
  transformed_coordinates <- transformed$tau(
    transformed_optimizer$par[1:3], transformed
  )
  output_jacobian <- diag(3L)
  output_jacobian[1L, 1L] <- dnotExp(transformed_coordinates[1L])
  output_jacobian[2L, 2L] <- -dnotExp(transformed_coordinates[2L])
  transformed_tau <- notExp(transformed_coordinates[3L])
  output_jacobian[3L, 3L] <-
    dnotExp(transformed_coordinates[3L]) * transformed$theta0_range /
    (1 + transformed_tau)^2
  base_covariance <- solve(bounded_precision)
  transformed_expected <- output_jacobian %*% user_jacobian %*%
    base_covariance[1:3, 1:3] %*% t(user_jacobian) %*%
    t(output_jacobian)
  transformed_result <- obs_info_0(
    transformed, transformed_optimizer, imle = TRUE
  )
  if (max(abs(as.matrix(transformed_result$II_nev_it) -
              base_covariance[1:3, 1:3])) > 1e-7 ||
      max(abs(as.matrix(transformed_result$II_nev) -
              transformed_expected)) > 1e-7 ||
      max(abs(as.matrix(transformed_result$II_calp) -
              base_covariance[4, 4, drop = FALSE])) > 1e-7) {
    stop("Transformed event covariance propagation is incorrect",
         call. = FALSE)
  }
  # Elimination of nuisance parameters with a singular information matrix. The
  # third and fourth nuisance columns are collinear (one null direction) and the
  # scales span many orders of magnitude; the exact answer is obtained by dropping
  # the redundant column.
  set.seed(1)
  J_n <- matrix(rnorm(40L * 4L), 40L) %*% diag(c(1e3, 1, 1e-3, 1))
  J_n[, 4L] <- 7 * J_n[, 3L]
  J_0 <- cbind(J_n[, 1L] / 1e3 + rnorm(40L), J_n[, 3L] * 1e3 + rnorm(40L))
  schur <- function(inverse, J) {
    B <- crossprod(J, J_0)
    crossprod(J_0) - t(B) %*% as.matrix(inverse) %*% B
  }
  J_r <- J_n[, 1:3]
  schur_expected <- schur(solve(crossprod(J_r), tol = 0), J_r)
  eliminated <- nuisance_ginv(crossprod(J_n))
  if (eliminated$nnull != 1L ||
      max(abs(schur(eliminated$inv, J_n) / schur_expected - 1)) > 1e-7) {
    stop("Singular nuisance information was not eliminated correctly",
         call. = FALSE)
  }
  regular <- nuisance_ginv(crossprod(J_r))
  if (regular$nnull != 0L ||
      max(abs(schur(regular$inv, J_r) / schur_expected - 1)) > 1e-7) {
    stop("Generalized inverse of a nonsingular matrix is incorrect",
         call. = FALSE)
  }
  # Covariance of parameters of interest: undetermined parameters are undefined
  # (NA) and the others keep their exact variance.
  A_i <- matrix(c(4, 1, 0, 1, 2, 0, 0, 0, 0), 3L)
  V_i <- as.matrix(interest_cov(A_i))
  if (!all(is.na(V_i[3L, ])) || !all(is.na(V_i[, 3L])) ||
      max(abs(V_i[1:2, 1:2] - solve(A_i[1:2, 1:2]))) > 1e-12 ||
      !all(is.na(as.matrix(interest_cov(matrix(1, 2L, 2L))))) ||
      !is.na(as.matrix(interest_cov(matrix(0, 1L, 1L)))) ||
      max(abs(as.matrix(interest_cov(precision)) - expected_covariance)) >
        1e-12) {
    stop("Covariance with undetermined parameters is incorrect", call. = FALSE)
  }

  # info_ll_0 for a joint benchmark/new-event linear model with common
  # coefficients, two calibration parameters, and two event parameters. The exact
  # covariances come from the full joint Jacobian after removing redundant columns.
  source(file.path(tdir, "info_likelihood_0.r"), local = TRUE)
  joint_model <- function(X_b, X_e) {
    pc <- new.env(parent = emptyenv())
    pc$nev <- TRUE; pc$H <- 1L; pc$ntheta0 <- 2L; pc$ncalp <- 2L
    pc$pbeta <- 3L; pc$ptbeta <- 0L; pc$pvc_1 <- 0L; pc$pvc_2 <- 0L
    pc$cal_par_names <- c("c1", "c2")
    pc$tryCatch.W.E <- tryCatch.W.E
    diagonal <- function(n) list(list((seq_len(n) - 1L) * n + seq_len(n)))
    n <- c(nrow(X_b), nrow(X_e))
    pc$h <- list(list(
      nev = c(FALSE, TRUE), pbeta = 3L, Rh = 1L, nsource = 2L,
      nsource_groups = 2L, Source_Groups = list(1L, 2L),
      n = list(n[1L], n[2L]), X = list(list(X_b), list(X_e)), g = "g_lin",
      cal_par_names = pc$cal_par_names,
      i = list(list(cov_pairs = diagonal(n[1L])),
               list(cov_pairs = diagonal(n[2L])))
    ))
    pc$gfm <- list(g_lin = function(z, pm) {
      if (pm$cal) {
        list(jbeta = pm$X[, 1:3], jcalp = pm$X[, 4:5])
      } else {
        list(jbeta = pm$X[, 1:3], jtheta = pm$X[, 4:5])
      }
    })
    opt <- list(theta0 = c(0, 0), calp = c(0, 0), beta = c(0, 0, 0), eps = 0)
    result <- NULL
    utils::capture.output(result <- info_ll_0(opt, pc))
    result
  }
  exact_sd <- function(X_b, X_e, drop) {
    J <- rbind(cbind(X_b, 0, 0), cbind(X_e[, 1:3], 0, 0, X_e[, 4:5]))
    out <- rep(NA_real_, 7L)
    use <- setdiff(1:7, drop)
    scale <- sqrt(colSums(J[, use]^2))
    J_s <- sweep(J[, use], 2L, scale, "/")
    out[use] <- sqrt(diag(solve(crossprod(J_s)))) / scale
    out                                          # beta (3), calp (2), theta0 (2)
  }
  check_joint <- function(X_b, X_e, drop, undefined, label) {
    result <- joint_model(X_b, X_e)
    expected <- exact_sd(X_b, X_e, drop)[c(6:7, 4:5)]
    expected[undefined] <- NA_real_
    actual <- suppressWarnings(sqrt(c(diag(as.matrix(result$II_nev)),
                                      diag(as.matrix(result$II_calp)))))
    if (!identical(is.na(actual), is.na(expected)) ||
        any(abs(actual / expected - 1) > 1e-5, na.rm = TRUE)) {
      stop(sprintf("Joint information with %s is incorrect (%s; expected %s)",
                   label, paste(signif(actual, 4), collapse = ", "),
                   paste(signif(expected, 4), collapse = ", ")), call. = FALSE)
    }
  }
  # Rounding error lets chol() succeed on some singular matrices, so each case is
  # repeated over many random designs.
  for (seed in 1:25) {
    set.seed(seed)
    X_b <- matrix(rnorm(30L * 5L), 30L) %*% diag(c(1e3, 1, 1e-1, 1e2, 1e-1))
    X_e <- matrix(rnorm(12L * 5L), 12L) %*% diag(c(1e3, 1, 1e-1, 1e2, 1e-1))
    X_b[, 5L] <- X_b[, 5L] + 0.1 * X_b[, 2L]
    X_e[, 5L] <- X_e[, 5L] + 0.1 * X_e[, 2L]
    check_joint(X_b, X_e, integer(), integer(), "no singular block")
    X_c <- X_b; X_c[, 4L] <- 1e3 * X_b[, 5L]       # calp not separable
    check_joint(X_c, X_e, 4L, 3:4, "singular calibration parameters")
    X_h <- X_e; X_h[, 5L] <- 0                     # second event parameter unknown
    check_joint(X_b, X_h, 7L, 2L, "an undetermined event parameter")
    X_s <- X_e; X_s[, 4L] <- 1e3 * X_e[, 5L]       # event parameters not separable
    check_joint(X_b, X_s, 6L, 1:2, "inseparable event parameters")
    X_n <- X_b; X_n[, 1L] <- 1e3 * X_b[, 3L]       # collinear forward model terms
    X_m <- X_e; X_m[, 1L] <- 1e3 * X_e[, 3L]
    check_joint(X_n, X_m, 1L, integer(), "singular forward model coefficients")
  }

  # Undefined confidence limits stay undefined through the bound transform, also
  # when several parameters share a bound type.
  limits_pc <- new.env(parent = emptyenv())
  limits_pc$itheta0_bounds <- list(1:2, integer(), integer())
  limits_pc$theta0_bounds <- matrix(c(1, 2, Inf, Inf), 2L)
  limits_pc$notExp <- notExp
  limits_pc$transform <- transform
  limits <- transform_limits(c(1.5, NA), limits_pc)
  if (!is.na(limits[2L]) || abs(limits[1L] - (1 + notExp(1.5))) > 1e-12) {
    stop("Undefined confidence limits are not handled", call. = FALSE)
  }

  # The conditioning report must not describe an indefinite matrix as
  # well-conditioned, and must name the offending direction.
  source(file.path(tdir, "conditioning_report.r"), local = TRUE)
  report <- function(M) utils::capture.output(
    report_conditioning(M, param_names = c("W", "HOB")))
  indefinite <- report(diag(c(23.3, -3.36e-6)))
  if (any(grepl("well-conditioned", indefinite)) ||
      !any(grepl("condition number undefined", indefinite)) ||
      !any(grepl("direction 1 .*HOB \\((-)?1.00\\)", indefinite)) ||
      !any(grepl("well-conditioned", report(diag(c(30.4, 0.227)))))) {
    stop("Conditioning report is inconsistent", call. = FALSE)
  }

  message(paste(
    "Calibration, event, bounded, transformed, and singular-nuisance",
    "information assertions passed"
  ))
})
