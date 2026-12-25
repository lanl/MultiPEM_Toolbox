########################################################################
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

# directory to test files
tdir = "Code"

print("***** test_cov.r *****")
cat("\n")
source(paste(tdir,"/test_cov.r",sep=""),local=TRUE)
cat("\n")

print("***** test_fme.r *****")
cat("\n")
source(paste(tdir,"/test_fme.r",sep=""),local=TRUE)
cat("\n")

print("***** test_samplers.r *****")
cat("\n")
source(paste(tdir,"/test_samplers.r",sep=""),local=TRUE)
cat("\n")

print("***** test_smc.r *****")
cat("\n")
source(paste(tdir,"/test_smc.r",sep=""),local=TRUE)
cat("\n")

print("***** test_information.r *****")
cat("\n")
source(paste(tdir,"/test_information.r",sep=""),local=TRUE)
cat("\n")

print("***** test_param_blocks.r *****")
cat("\n")
source(paste(tdir,"/test_param_blocks.r",sep=""),local=TRUE)
cat("\n")

print("***** test_native_scale.r *****")
cat("\n")
source(paste(tdir,"/test_native_scale.r",sep=""),local=TRUE)
cat("\n")

print("***** test_extract_estimates.r *****")
cat("\n")
source(paste(tdir,"/test_extract_estimates.r",sep=""),local=TRUE)
cat("\n")

print("***** test_reference_prior.r *****")
cat("\n")
source(paste(tdir,"/test_reference_prior.r",sep=""),local=TRUE)
