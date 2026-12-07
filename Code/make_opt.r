########################################################################
#                                                                      #
# This file contains code for organizing the parameter values provided #
# to the function into a labeled list by block (theta0, calp, w_eiv,   #
# beta, tbeta, vc_1, vc_2, eps).                                       #
#                                                                      #
# The block order and sizes come from param_blocks.r (the single       #
# source of truth); make_opt() slices `xfin` by the index ranges that  #
# oracle returns rather than re-deriving the offsets by hand. The      #
# returned list structure is unchanged from the prior implementation.  #
# param_blocks.r must be sourced before this file (the calc_* drivers  #
# source it immediately prior).                                        #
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

make_opt = function(xfin, pc)
{
  # non-Bayesian (nmpars-length) blocks of the calibration layout, in order
  blk = Filter(function(b) !isTRUE(b$bayes), param_blocks(pc, "calibration"))

  # concatenate the xfin values for all blocks of a given group, in block order
  grab = function(g) {
    bs = Filter(function(b) b$group == g, blk)
    if( !length(bs) ) return(NULL)
    unlist(lapply(bs, function(b) xfin[b$idx]), use.names = FALSE)
  }

  # list of parameter values (same elements / gating as the prior hand-rolled walk)
  opt = list()

  # new event inference parameters
  if( exists("nev",where=pc,inherits=FALSE) && pc$nev ){
    opt$theta0 = grab("theta0")
  }

  # calibration inference parameters
  if( pc$ncalp > 0 ){
    xfin_calp = grab("calp")
    names(xfin_calp) = pc$cal_par_names
    opt$calp = xfin_calp
  }

  # errors-in-variables inference parameters
  if( pc$nsource > 0 ){
    xfin_eiv = grab("eiv")
    names(xfin_eiv) = pc$eiv_sources
    opt$w_eiv = xfin_eiv
  }

  # common coefficients by response
  if( pc$pbeta > 0 ){
    opt$beta = grab("beta")
  }

  # emplacement condition dependent coefficients by response
  if( pc$ptbeta > 0 ){
    opt$tbeta = grab("betat")
  }

  # variance components by response
  if( pc$pvc_1 > 0 ){
    opt$vc_1 = grab("vc_1")
  }
  if( pc$pvc_2 > 0 ){
    opt$vc_2 = grab("vc_2")
  }

  # observational error covariance parameters
  opt$eps = grab("eps")

  return(opt)
}
