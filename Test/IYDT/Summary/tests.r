adir <- "../Code"
tdir <- "../Test"
gdir <- "../../Code"
# print_ss computes native-scale obs-error covariance and coefficient values via
# the shared native_scale.r helpers (obs_err_native, coef_native) and sources the
# printed values / SE-CI from p_cal$est via extract_estimates.r's est_native()
# accessor (falling back to the inline helpers when the fixture carries no $est);
# source both first so the standalone print_ss call below resolves those functions
# (param_blocks.r underpins extract_estimates.r).
source(file.path(gdir, "param_blocks.r"), local = TRUE)
source(file.path(gdir, "native_scale.r"), local = TRUE)
source(file.path(gdir, "extract_estimates.r"), local = TRUE)
source(file.path(adir, "print_sumstats.r"), local = TRUE)
source(file.path(adir, "print_sumstats_0.r"), local = TRUE)
message("***** IYDT summary-output tests *****")
source(file.path(tdir, "test_summary.r"), local = TRUE)
