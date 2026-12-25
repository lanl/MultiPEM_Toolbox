check_prior_gradient <- function(label, log_prior, gradient, value, params, ...)
{
  log_value <- log_prior(value, params, ...)
  if (length(log_value) != 1L || !is.finite(log_value)) {
    stop(sprintf("%s returned an invalid log density", label), call. = FALSE)
  }
  analytical <- as.numeric(gradient(value, params, ...))
  numerical <- as.numeric(numDeriv::grad(log_prior, value, p = params, ...))
  assert_close(
    analytical, numerical, label, atol = 1e-7, rtol = 1e-7
  )
  message(sprintf("%s passed", label))
}

normal_params <- list(
  pi_w_mu = log(20), pi_w_sd = 1.3,
  pi_h_mu = 2.5, pi_h_sd = 18,
  pi_c_mu = log(1.2), pi_c_sd = 0.7
)

for (value in list(c(log(0.8), -10), c(log(25), 12))) {
  check_prior_gradient("IYDT event prior gradient", lp_0, lq_0, value, normal_params)
}
for (value in c(log(0.5), log(3))) {
  check_prior_gradient(
    "IYDT calibration prior gradient", lp_c, lq_c, value, normal_params
  )
  check_prior_gradient("IYDT yield prior gradient", lp_w, lq_w, value, normal_params)
}

# Seismic and optical coefficient priors are reference priors, evaluated here at
# small benchmark designs with the production Jacobians.
reference_params <- function(jacobian, X, pbeta, spec, iresp)
{
  pc <- new.env()
  design <- list(g = jacobian, params = list(
    pbeta = pbeta, X = X, cal = FALSE, ncalp = 0, iresp = iresp,
    yield_scaling = 1 / 3, notExp = notExp, dnotExp = dnotExp,
    coef_reparam = spec
  ))
  pc$ref_prior <- list("1:1:0" = design)
  pc$lp_ref <- lp_ref
  pc$lq_ref <- lq_ref
  pc
}
block <- list(hh = 1L, rr = 1L, tt = NULL)

seismic_spec <- list(list(idx = 3L, sign = -1))
seismic_x <- cbind(
  lRange = c(5.7, 6.9, 7.4, 8.1, 6.2, 7.8, 5.9, 8.4),
  W = c(4.5, 9.2, 14, 16.1, 11.5, 13.2, 15, 12.4),
  C2N = c(log(2), 0, 0, log(2), 0, 0, log(2), 0),
  HOB = c(1.9, -20, 60, -210, 15, -4, 90, 40)
)
seismic_params <- reference_params(g_s, seismic_x, 5, seismic_spec, TRUE)
for (beta in list(c(-9.5, -1.4, 0.2, 3, -0.4), c(-6, -1.6, 1.5, 6, 0.8),
                  c(0.8, -1.8, -1.4, -2, 1))) {
  check_prior_gradient(
    paste("IYDT seismic coefficient prior gradient", beta[3]),
    lp_s, lq_s, beta, seismic_params, spec = seismic_spec, index = block
  )
}

optical_spec <- list(list(idx = 3L, sign = 1), list(idx = 4L, sign = 1))
optical_x <- cbind(
  W = c(12.1, 14.5, 15.2, 16.3, 17, 15.8, 16.6),
  HOB = c(91, 137, 213, 61, 305, 460, 150)
)
optical_params <- reference_params(g_o, optical_x, 4, optical_spec, FALSE)
for (beta in list(c(-10, 0.37, -0.4, -0.1), c(-8, 0.4, 1.4, 0.3),
                  c(-9, 0.3, 0.5, 1.2))) {
  check_prior_gradient(
    paste("IYDT optical coefficient prior gradient", paste(beta[3:4], collapse = ",")),
    lp_o, lq_o, beta, optical_params, spec = optical_spec, index = block
  )
}
