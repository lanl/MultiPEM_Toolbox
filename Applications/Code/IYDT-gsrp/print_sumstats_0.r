########################################################################
#                                                                      #
# This file contains code for organizing and printing the new event    #
# (and, if relevant, the calibration) parameter estimates provided to  #
# the function. If a parameter matrix is provided along with quantile  #
# levels, the parameter quantiles are computed in addition to the      #
# parameter mean. All results are printed.                             #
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

print_ss_0 = function(xfin, pc, ci=NULL, levels=NULL)
{
  # Standard deviation from a vector of variances (the diagonal of an
  # information-matrix inverse). Returns NA for negative/non-finite "variances"
  # (ill-conditioned information) instead of emitting sqrt() NaN warnings, and
  # notes it once. See conditioning_report.r for which directions are the cause.
  safe_sd = function(v, note=TRUE)
  {
    v = as.numeric(v)
    bad = !is.finite(v) | v < 0
    out = rep(NA_real_, length(v))
    out[!bad] = sqrt(v[!bad])
    if( any(bad) && note ){
      print(paste("SE undefined (ill-conditioned information) for ",
                  sum(bad)," parameter(s); see conditioning report.",sep=""))
    }
    out
  }

  # objects in pc
  pnames = names(pc)

  # Source the printed native values and SE/CI covariance from the stage-2
  # p_cal$est (the `_0` keys, so a 2-stage run's calibration est$mle/$map/$post
  # are untouched): `est` is this call's event component (posterior / MAP / MLE);
  # `uq` is the co-located event observed-information for SE/CI. est_native()
  # returns NULL when p_cal$est is absent, so each section falls back to its
  # inline computation and output is unchanged.
  est = if( !is.vector(xfin) ){ pc$est$post_0
        } else if( isTRUE(pc$iPrior) ){ pc$est$map_0 } else { pc$est$mle_0 }
  uq = pc$est$mle_0$uq

  # If xfin is a matrix and percentiles (levels) are provided,
  # extract them prior to collapsing xfin to the column mean
  # vector
  if( !is.vector(xfin) ){
    sfin = xfin
    if( !is.null(levels) ){ nlevels = length(levels) }
  }

  # print new event inference parameters
  print("NEW EVENT INFERENCE PARAMETERS")
  cat("\n")
  if( !is.vector(xfin) ){
    # Native event parameters (posterior draws). Source the canonical native
    # transform from est$post_0; fall back to the canonical row-wise transform
    # (tau then pc$transform -- the SAME formula used by the point branch, the
    # forward model, and extract_estimates) when p_cal$est is absent, applying
    # the both-sided-bounded transform via pc$transform.
    stheta0 = est_native(est, "theta0")
    if( is.null(stheta0) ){
      stheta0 = as.matrix(sfin[,1:pc$ntheta0])
      iit0 = exists("itransform",where=pc,inherits=FALSE) && pc$itransform
      ibd0 = exists("itheta0_bounds",where=pc,inherits=FALSE)
      if( iit0 || ibd0 ){
        for( ii in 1:nrow(stheta0) ){
          v = stheta0[ii,]
          if( iit0 ){ v = pc$tau(v,pc=pc) }
          if( ibd0 ){ v = pc$transform(v,pc=pc) }
          stheta0[ii,] = v
        }
      }
    }
    stheta0 = as.matrix(stheta0)
    colnames(stheta0) = pc$theta_names
    print(paste("POSTERIOR MEAN: ",round(apply(stheta0,2,mean),2),
          sep=""))
    cat("\n")
    print(paste("POSTERIOR SD: ",round(apply(stheta0,2,sd),2),
          sep=""))
    cat("\n")
    if( !is.null(levels) ){
      qfin = apply(stheta0,2,quantile,probs=levels)
      for( qq in 1:nlevels ){
        print(paste("LEVEL ",100*levels[qq],"%: ",
                    round(qfin[qq,],2),sep=""))
        cat("\n")
      }
    }
    print("CORRELATION MATRIX:")
    cat("\n")
    print(round(cor(stheta0),2))
    cat("\n")
    sfin = as.matrix(sfin[,-(1:pc$ntheta0)])
  } else {
    theta0_it = xfin[1:pc$ntheta0]
    names(theta0_it) = pc$theta_names
    # iit flags that a transform is in force (drives the CI propagation below).
    iit = ( exists("itransform",where=pc,inherits=FALSE) && pc$itransform ) ||
          exists("itheta0_bounds",where=pc,inherits=FALSE)
    # Native estimate: source from est; fall back to the canonical inline
    # transform (tau then pc$transform) when p_cal$est is absent.
    theta0 = est_native(est, "theta0")
    if( is.null(theta0) ){
      theta0 = theta0_it
      if( exists("itransform",where=pc,inherits=FALSE) ){
        if( pc$itransform ){ theta0 = pc$tau(theta0, pc=pc) }
      }
      if( exists("itheta0_bounds",where=pc,inherits=FALSE) ){
        theta0 = pc$transform(theta0, pc=pc)
      }
    }
    names(theta0) = pc$theta_names
    print("ESTIMATE: ")
    cat("\n")
    print(round(theta0,2))
    cat("\n")
    if( uq$acov_0 > 0 && !pc$iPrior ){
      if( uq$acov_0 >= 1 ){
        print("STANDARD DEVIATION FIXED MODEL PARAMETERS: ")
        cat("\n")
        theta0_sd_0 = safe_sd(diag(uq$II_nev_0))
        names(theta0_sd_0) = pc$theta_names
        print(round(theta0_sd_0,2))
        cat("\n")
        print("CORRELATION MATRIX FIXED MODEL PARAMETERS: ")
        cat("\n")
        if( pc$ntheta0 > 1 ){ ISD_nev_0 = diag(1/theta0_sd_0)
        } else { ISD_nev_0 = 1/theta0_sd_0 }
        C_nev_0 = ISD_nev_0 %*% uq$II_nev_0 %*% ISD_nev_0
        rownames(C_nev_0) = pc$theta_names
        colnames(C_nev_0) = pc$theta_names
        print(round(as.matrix(C_nev_0),2))
        cat("\n")
      }
      if( uq$acov_0 == 2 ){
        print("STANDARD DEVIATION: ")
        cat("\n")
        theta0_sd = safe_sd(diag(uq$II_nev))
        names(theta0_sd) = pc$theta_names
        print(round(theta0_sd,2))
        cat("\n")
        print("CORRELATION MATRIX: ")
        cat("\n")
        if( pc$ntheta0 > 1 ){ ISD_nev = diag(1/theta0_sd)
        } else { ISD_nev = 1/theta0_sd }
        C_nev = ISD_nev %*% uq$II_nev %*% ISD_nev
        rownames(C_nev) = pc$theta_names
        colnames(C_nev) = pc$theta_names
        print(round(as.matrix(C_nev),2))
        cat("\n")
      }
      if( !is.null(ci) ){
        for( qq in 1:length(ci) ){
          z_alpha = qnorm((1-ci[qq])/2,lower.tail=FALSE)
          if( uq$acov_0 >= 1 ){
            if( iit ){
              lb_0 = theta0_it -
                     z_alpha*safe_sd(diag(uq$II_nev_0_it),note=FALSE)
              ub_0 = theta0_it +
                     z_alpha*safe_sd(diag(uq$II_nev_0_it),note=FALSE)
              if( exists("itransform",where=pc,inherits=FALSE) ){
                if( pc$itransform ){
                  bmat = rbind(lb_0,ub_0)
                  if( pc$ntheta0 > 1 ){
                    bcall = "expand.grid("
                    for( rr in 1:(pc$ntheta0-1) ){
                      bcall = paste(bcall,"bmat[,",rr,"],",sep="")
                    }
                    bcall = paste(bcall,"bmat[,pc$ntheta0])",sep="")
                    bmat = eval(parse(text=bcall))
                  }
                  tbmat = NULL
                  for( rr in 1:nrow(bmat) ){
                    tbmat = rbind(tbmat,pc$tau(bmat[rr,],pc=pc))
                  }
                  lb_0 = apply(tbmat,2,min)
                  ub_0 = apply(tbmat,2,max)
                }
              }
              if( exists("itheta0_bounds",where=pc,inherits=FALSE) ){
                lb_0 = transform_limits(lb_0, pc)
                ub_0 = transform_limits(ub_0, pc)
              }
            } else {
              lb_0 = theta0 -
                     z_alpha*safe_sd(diag(uq$II_nev_0),note=FALSE)
              ub_0 = theta0 +
                     z_alpha*safe_sd(diag(uq$II_nev_0),note=FALSE)
            }
            print(paste(100*ci[qq],"%: ",
                        "CONFIDENCE INTERVAL FIXED MODEL PARAMETERS:",
                        sep=""))
            cat("\n")
            ci_mat_0 = rbind(lb_0,ub_0)
            colnames(ci_mat_0) = pc$theta_names
            print(round(ci_mat_0,2))
            cat("\n")
          }
          if( uq$acov_0 == 2 ){
            if( iit ){
              lb = theta0_it -
                   z_alpha*safe_sd(diag(uq$II_nev_it),note=FALSE)
              ub = theta0_it +
                   z_alpha*safe_sd(diag(uq$II_nev_it),note=FALSE)
              if( exists("itransform",where=pc,inherits=FALSE) ){
                if( pc$itransform ){
                  bmat = rbind(lb,ub)         
                  if( pc$ntheta0 > 1 ){
                    bcall = "expand.grid("
                    for( rr in 1:(pc$ntheta0-1) ){
                      bcall = paste(bcall,"bmat[,",rr,"],",sep="")
                    }
                    bcall = paste(bcall,"bmat[,pc$ntheta0])",sep="")
                    bmat = eval(parse(text=bcall))
                  }
                  tbmat = NULL
                  for( rr in 1:nrow(bmat) ){
                    tbmat = rbind(tbmat,pc$tau(bmat[rr,],pc=pc))
                  }
                  lb = apply(tbmat,2,min)
                  ub = apply(tbmat,2,max)
                }
              }
              if( exists("itheta0_bounds",where=pc,inherits=FALSE) ){
                lb = transform_limits(lb, pc)
                ub = transform_limits(ub, pc)
              }
            } else {
              lb = theta0 - z_alpha*safe_sd(diag(uq$II_nev),note=FALSE)
              ub = theta0 + z_alpha*safe_sd(diag(uq$II_nev),note=FALSE)
            }
            print(paste(100*ci[qq],"%: ","CONFIDENCE INTERVAL:",sep=""))
            cat("\n")
            ci_mat = rbind(lb,ub)
            colnames(ci_mat) = pc$theta_names
            print(round(ci_mat,2))
            cat("\n")
          }
        }
      }
    }
    xfin = xfin[-(1:pc$ntheta0)]
    cat("\n")
  }

  # print calibration inference parameters
  if( !pc$iPrior && pc$ncalp > 0 ){
    print("CALIBRATION INFERENCE PARAMETERS")
    cat("\n")
    if( is.vector(xfin) ){
      # Calibration point (identity native, fixed from the calibration stage).
      # The event MLE vector is theta0-only, so est$mle_0 carries no calp block
      # and this sources via the inline fallback; kept for a uniform pattern.
      calp = est_native(est, "calp")
      if( is.null(calp) ){ calp = xfin[1:pc$ncalp] }
      names(calp) = pc$cal_par_names
      print("ESTIMATE: ")
      cat("\n")
      print(round(calp,2))
      cat("\n")
      if( uq$acov_cal && !pc$iPrior ){
        print("STANDARD DEVIATION: ")
        cat("\n")
        calp_sd = safe_sd(diag(uq$II_calp))
        names(calp_sd) = pc$cal_par_names
        print(round(calp_sd,2))
        cat("\n")
        print("CORRELATION MATRIX: ")
        cat("\n")
        if( pc$ncalp > 1 ){ ISD_calp = diag(1/calp_sd)
        } else { ISD_calp = 1/calp_sd }
        C_calp = ISD_calp %*% uq$II_calp %*% ISD_calp
        rownames(C_calp) = pc$cal_par_names
        colnames(C_calp) = pc$cal_par_names
        print(round(as.matrix(C_calp),2))
        cat("\n")
        if( !is.null(ci) ){
          for( qq in 1:length(ci) ){
            z_alpha = qnorm((1-ci[qq])/2,lower.tail=FALSE)
            lb = calp - z_alpha*safe_sd(diag(uq$II_calp),note=FALSE)
            ub = calp + z_alpha*safe_sd(diag(uq$II_calp),note=FALSE)
            print(paste(100*ci[qq],"%: ","CONFIDENCE INTERVAL:",sep=""))
            cat("\n")
            ci_mat = rbind(lb,ub)
            colnames(ci_mat) = pc$cal_par_names
            print(round(ci_mat,2))
            cat("\n")
          }
        }
      }
      xfin = xfin[-(1:pc$ncalp)]
      cat("\n")
    }
  }
  return(pc)
}
