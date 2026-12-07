tdir <- "../Test"
source(file.path(tdir, "test_bayes_smoke.r"), local = TRUE)
source(file.path(tdir, "test_complete_smoke.r"), local = TRUE)

message("***** IYDT complete (joint) analysis smoke test *****")
run_complete_smoke(
  file.path("..", "Smoke", "Runfiles", "IYDT-gsrp", "Crater", "I-SUGAR"),
  "IYDT Crater I-SUGAR"
)
