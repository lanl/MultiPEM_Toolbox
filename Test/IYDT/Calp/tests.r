tdir <- "../Test"
source(file.path(tdir, "test_bayes_smoke.r"), local = TRUE)
source(file.path(tdir, "test_calp_smoke.r"), local = TRUE)

message("***** IYDT calibration-parameter (calp) MLE test *****")
run_calp_smoke(
  file.path("..", "Smoke", "Runfiles", "IYDT-gsrp", "Seismic", "I-SUGAR-hob-0-c2n"),
  "IYDT Seismic I-SUGAR-hob-0-c2n"
)
