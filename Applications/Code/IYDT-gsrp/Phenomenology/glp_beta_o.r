########################################################################
#                                                                      #
# This file contains code for computing the gradient of the log-prior  #
# distribution of the optical forward model coefficient parameters     #
# (beta).                                                              #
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

#
# Optical log-prior distribution
#  beta   : vector containing all forward model coefficients
#     p   : list of fixed parameters
#

lq_o <- function(beta,p,spec)
{
  i1 <- spec[[1]]$idx
  i2 <- spec[[2]]$idx
  g <- rep(0,length(beta))
  t1 <- p$dnotExp(beta[i1])
  g[i1] <- -t1/p$notExp(beta[i1])+p$d2notExp(beta[i1])/t1
  t2 <- p$dnotExp(beta[i2])
  g[i2] <- -t2/p$notExp(beta[i2])+p$d2notExp(beta[i2])/t2
  return(g)
}
