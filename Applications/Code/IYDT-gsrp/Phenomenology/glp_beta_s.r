########################################################################
#                                                                      #
# This file contains code for computing the gradient of the log-prior  #
# distribution of the seismic forward model coefficient parameters     #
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
# Seismic log-prior gradient: reference prior for the forward model
# coefficients (see reference_prior.r in the general code directory)
#  beta   : vector containing all forward model coefficients
#     p   : list of fixed parameters
#  spec   : coefficient-transform specification (not used; the
#           forward model Jacobian accounts for it)
#  index  : phenomenology, response, and emplacement condition
#

lq_s <- function(beta,p,spec,index){ p$lq_ref(beta,p,index) }
