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

require(numDeriv) # numerical derivatives package
set.seed(10) # set random number seed

pbeta <- 4 # number of statistical coefficients
ntest <- 6 # number of test inputs

# Optical
ncov <- 2 # number of known covariates
X <- matrix(0,ntest,ncov) # known covariate matrix
X[,1] <- log(runif(ntest,min=0.5,max=10^6)) # log yield
X[,2] <- runif(ntest,min=-10,max=100) # HOB/DOB
colnames(X) <- c("W","HOB") # known covariate names
psim <- list() # list collecting info for calculations
psim$pbeta <- pbeta # number of statistical coefficients
psim$yield_scaling <- 1/3 # yield scaling coefficient
psim$X <- X # known covariates
psim$cal <- FALSE # indicator of global calibration parameters
psim$notExp <- notExp # transformation to positive reals
psim$dnotExp <- dnotExp # derivative of notExp
psim$coef_reparam <- list(list(idx = 3L, sign = 1), list(idx = 4L, sign = 1)) # optical coef-reparam spec

nsim <- 5 # number of test betas
for(ii in 1:nsim){
  zeta <- runif(pbeta,min=-10,max=10) # unknown variables
  fsim <- f_o(zeta, psim) # call optical forward model
  gsim <- g_o(zeta, psim) # call optical jacobian(s)
  jnum <- jacobian(f_o, zeta, method.args=list(r=6),
                   params=psim) # numerical jacobian
  print("zeta")
  print(zeta)
  print("calculated forward model")
  print(fsim)
  print("calculated jacobian(s)")
  print(gsim)
  print("numerical jacobian")
  print(jnum)
  print("analytical/numerical Jacobian check")
  assert_jacobian_close(gsim, jnum)
  cat("\n\n")
}
