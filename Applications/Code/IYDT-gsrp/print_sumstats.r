########################################################################
#                                                                      #
# This file contains code for organizing and printing the parameter    #
# estimates provided to the function. If a parameter matrix is         #
# provided along with quantile levels, the parameter quantiles are     #
# computed in addition to the parameter mean. All results are printed. #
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

print_ss = function(xfin, pc, ci=NULL, levels=NULL)
{
  # Native-scale obs-error variances + upper-triangular correlations are computed
  # by the shared native_scale.r::obs_err_native (sourced into this frame by the
  # driver, alongside the coef_native used above) -- the single definition of the
  # Cholesky-factor -> (variances, correlations) math; used in the OBSERVATIONAL
  # ERROR COVARIANCE section below.

  # Standard deviation from a vector of variances (the diagonal of an
  # information-matrix inverse). An ill-conditioned MLE/MAP information matrix
  # can yield negative or non-finite "variances", for which sqrt() would emit a
  # "NaNs produced" warning. We return NA for those entries instead (so the
  # printed SE/CI shows NA rather than a spurious number) and note it once. See
  # the conditioning report (conditioning_report.r) for which directions are the
  # cause.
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

  # Source the printed native values and the SE/CI covariance from the
  # pre-computed p_cal$est (making it load-bearing): `est` is the component for
  # this call -- posterior for a sample matrix, else MAP (iPrior) or MLE; `uq` is
  # the co-located MLE covariance / observed-information for SE/CI. est_native()
  # returns NULL when p_cal$est is absent (tryCatch-guarded hooks), in which case
  # each section falls back to its inline computation, so output is unchanged.
  est = if( !is.vector(xfin) ){ pc$est$post
        } else if( isTRUE(pc$iPrior) ){ pc$est$map } else { pc$est$mle }
  uq = pc$est$mle$uq

  # If xfin is a matrix and percentiles (levels) are provided,
  # extract them prior to collapsing xfin to the column mean
  # vector
  if( !is.vector(xfin) ){
    sfin = xfin
    if( !is.null(levels) ){ nlevels = length(levels) }
  }

  # print new event inference parameters
  if( exists("nev",where=pc,inherits=FALSE) && pc$nev ){
    print("NEW EVENT INFERENCE PARAMETERS")
    cat("\n")
    if( !is.vector(xfin) ){
      # Native event parameters (posterior draws). Source the canonical native
      # transform from est$post; fall back to the canonical row-wise transform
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
              print(paste(100*ci[qq],"%: ","CONFIDENCE INTERVAL:",
                          sep=""))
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
  }

  # print calibration inference parameters
  if( pc$ncalp > 0 ){
    # Co-located MLE covariance / observed-information, resolved into uq at
    # the top.
    Sigma_mle = uq
    print("CALIBRATION INFERENCE PARAMETERS")
    cat("\n")
    if( !is.vector(xfin) ){
      # Calibration parameters (native == optimization scale: identity). Source
      # the draws from est$post; fall back to the raw columns when est is absent.
      scalp = est_native(est, "calp")
      if( is.null(scalp) ){ scalp = sfin[,1:pc$ncalp] }
      scalp = as.matrix(scalp)
      colnames(scalp) = pc$cal_par_names
      print(paste("POSTERIOR MEAN: ",round(apply(scalp,2,mean),2),
            sep=""))
      cat("\n")
      print(paste("POSTERIOR SD: ",round(apply(scalp,2,sd),2),
            sep=""))
      cat("\n")
      if( !is.null(levels) ){
        qfin = apply(scalp,2,quantile,probs=levels)
        for( qq in 1:nlevels ){
          print(paste("LEVEL ",100*levels[qq],"%: ",
                      round(qfin[qq,],2),sep=""))
          cat("\n")
        }
      }
      print("CORRELATION MATRIX:")
      cat("\n")
      print(round(cor(scalp),2))
      cat("\n")
      sfin = as.matrix(sfin[,-(1:pc$ncalp)])
    } else {
      # Calibration point estimate (identity native) from est; fall back inline.
      calp = est_native(est, "calp")
      if( is.null(calp) ){ calp = xfin[1:pc$ncalp] }
      names(calp) = pc$cal_par_names
      print("ESTIMATE: ")
      cat("\n")
      print(round(calp,2))
      cat("\n")
      if( Sigma_mle$acov_cal && !pc$iPrior ){
        print("STANDARD DEVIATION: ")
        cat("\n")
        calp_sd = safe_sd(diag(Sigma_mle$II_calp))
        names(calp_sd) = pc$cal_par_names
        print(round(calp_sd,2))
        cat("\n")
        print("CORRELATION MATRIX: ")
        cat("\n")
        if( pc$ncalp > 1 ){ ISD_calp = diag(1/calp_sd)
        } else { ISD_calp = 1/calp_sd }
        C_calp = ISD_calp %*% Sigma_mle$II_calp %*% ISD_calp
        rownames(C_calp) = pc$cal_par_names
        colnames(C_calp) = pc$cal_par_names
        print(round(as.matrix(C_calp),2))
        cat("\n")
        if( !is.null(ci) ){
          for( qq in 1:length(ci) ){
            z_alpha = qnorm((1-ci[qq])/2,lower.tail=FALSE)
            lb = calp - z_alpha*safe_sd(diag(Sigma_mle$II_calp),note=FALSE)
            ub = calp + z_alpha*safe_sd(diag(Sigma_mle$II_calp),note=FALSE)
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

  # print errors-in-variables inference parameters
  if( pc$nsource > 0 ){
    print("ERRORS-IN-VARIABLES YIELDS")
    cat("\n")
    if( !is.null(levels) ){
      sfin_eiv = sfin[,1:pc$nsource]
      colnames(sfin_eiv) = pc$eiv_sources
      print(paste("POSTERIOR MEAN: ",round(apply(as.matrix(
            sfin_eiv),2,mean),2),sep=""))
      cat("\n")
      qfin = apply(as.matrix(sfin_eiv),2,quantile,
                   probs=levels)
      for( qq in 1:nlevels ){
        print(paste("LEVEL ",100*levels[qq],"%: ",
                    round(qfin[qq,],2),sep=""))
        cat("\n")
      }
      sfin = as.matrix(sfin[,-(1:pc$nsource)])
    } else {
      xfin_eiv = xfin[1:pc$nsource]
      names(xfin_eiv) = pc$eiv_sources
      print(round(xfin_eiv,2))
      xfin = xfin[-(1:pc$nsource)]
      cat("\n")
    }
  }

  # print common coefficients by response
  if( pc$pbeta > 0 ){
    print("COMMON COEFFICIENTS")
    cat("\n")
    for( hh in 1:pc$H ){
      pnamesh = names(pc$h[[hh]])
      pbeta = sum(pc$h[[hh]]$pbeta)
      if( pbeta > 0 ){
        if( !is.null(levels) ){
          qbeta = as.matrix(sfin[,1:pbeta])
        } else {
          beta = xfin[1:pbeta]
        }
        for( rr in 1:pc$h[[hh]]$Rh ){
          if( pc$h[[hh]]$pbeta[rr] > 0 ){
            cat("\t")
            print(paste("Phenomenology: ",hh,
                        "; Response: ",rr,sep=""))
            cat("\n")
            if( !is.null(levels) ){
              cat("\t")
              qbetar = qbeta[,1:pc$h[[hh]]$pbeta[rr]]
              # Native reparametrized coefficients (coefficient-transform spec,
              # Option A): source the per-(hh,rr) draws from est$post; fall back to
              # the inline coef_native conversion when p_cal$est is absent.
              bn = est_native(est, "beta", hh, rr)
              qbetar = if( is.null(bn) ){
                         coef_native(qbetar, pc$h[[hh]]$beta_transform, pc)
                       } else { bn }
              print(paste("POSTERIOR MEAN: ",round(apply(as.matrix(
                    qbetar),2,mean),2),sep=""))
              cat("\n")
              qfin = apply(as.matrix(qbetar),
                           2,quantile,probs=levels)
              for( qq in 1:nlevels ){
                cat("\t")
                print(paste("LEVEL ",100*levels[qq],"%: ",
                            round(qfin[qq,],2),sep=""))
                cat("\n")
              }
              qbeta = as.matrix(qbeta[,-(1:pc$h[[hh]]$pbeta[rr])])
            } else {
              cat("\t")
              betar = beta[1:pc$h[[hh]]$pbeta[rr]]
              bn = est_native(est, "beta", hh, rr)
              betar = if( is.null(bn) ){
                        coef_native(betar, pc$h[[hh]]$beta_transform, pc)
                      } else { bn }
              print(round(betar,2))
              beta = beta[-(1:pc$h[[hh]]$pbeta[rr])]
              cat("\n")
            }
          }
        }
        if( !is.null(levels) ){
          sfin = as.matrix(sfin[,-(1:pbeta)])
        } else {
          xfin = xfin[-(1:pbeta)]
        }
      }
    }
  }

  # print emplacement condition dependent coefficients by response
  if( pc$ptbeta > 0 ){
    print("EMPLACEMENT CONDITION DEPENDENT COEFFICIENTS")
    cat("\n")
    for( hh in 1:pc$H ){
      pnamesh = names(pc$h[[hh]])
      ptbeta = sum(pc$h[[hh]]$ptbeta)
      if( ptbeta > 0 ){
        if( !is.null(levels) ){
          qbetat = as.matrix(sfin[,1:ptbeta])
        } else {
          betat = xfin[1:ptbeta]
        }
        for( tt in 1:pc$h[[hh]]$Th ){
          for( rr in 1:pc$h[[hh]]$Rh ){
            if( pc$h[[hh]]$pbetat[[tt]][rr] > 0 ){
              cat("\t")
              print(paste("Phenomenology: ",hh,"; Emplacement: ",tt,
                          "; Response: ",rr,sep=""))
              cat("\n")
              if( !is.null(levels) ){
                cat("\t")
                qbetatr = qbetat[,1:pc$h[[hh]]$pbetat[[tt]][rr]]
                # Native reparametrized coefficients (coefficient-transform spec,
                # Option A): source the per-(hh,rr,tt) draws from est$post; fall
                # back to the inline coef_native conversion when p_cal$est absent.
                bn = est_native(est, "betat", hh, rr, tt)
                qbetatr = if( is.null(bn) ){
                            coef_native(qbetatr, pc$h[[hh]]$betat_transform, pc)
                          } else { bn }
                print(paste("POSTERIOR MEAN: ",round(apply(as.matrix(
                            qbetatr),2,mean),2),sep=""))
                cat("\n")
                qfin = apply(as.matrix(qbetatr),
                             2,quantile,probs=levels)
                for( qq in 1:nlevels ){
                  cat("\t")
                  print(paste("LEVEL ",100*levels[qq],"%: ",
                              round(qfin[qq,],2),sep=""))
                  cat("\n")
                }
                qbetat = as.matrix(qbetat[,
                                   -(1:pc$h[[hh]]$pbetat[[tt]][rr])])
              } else {
                cat("\t")
                betatr = betat[1:pc$h[[hh]]$pbetat[[tt]][rr]]
                bn = est_native(est, "betat", hh, rr, tt)
                betatr = if( is.null(bn) ){
                           coef_native(betatr, pc$h[[hh]]$betat_transform, pc)
                         } else { bn }
                print(round(betatr,2))
                betat = betat[-(1:pc$h[[hh]]$pbetat[[tt]][rr])]
                cat("\n")
              }
            }
          }
        }
        if( !is.null(levels) ){
          sfin = as.matrix(sfin[,-(1:ptbeta)])
        } else {
          xfin = xfin[-(1:ptbeta)]
        }
      }
    }
  }

  # print variance components by response
  if( pc$pvc_1 > 0 ){
    print("SOURCE VARIANCE COMPONENTS")
    cat("\n")
    for( hh in 1:pc$H ){
      if( any(pc$h[[hh]]$pvc_1 > 0) ){
        for( rr in 1:pc$h[[hh]]$Rh ){
          if( pc$h[[hh]]$pvc_1[rr] > 0 ){
            cat("\t")
            print(paste("Phenomenology: ",hh,"; Response: ",rr,sep=""))
            cat("\n")
            if( !is.null(levels) ){
              cat("\t")
              # Native (exp-scale) source variance draws from est$post; fall back
              # to the inline exp() when p_cal$est is absent.
              vn = est_native(est, "vc_1", hh, rr)
              vmat = if( is.null(vn) ){
                       as.matrix(exp(sfin[,1:pc$h[[hh]]$pvc_1[rr]]))
                     } else { vn }
              print(paste("POSTERIOR MEAN: ",round(apply(vmat,2,mean),4),
                    sep=""))
              cat("\n")
              qfin = apply(vmat,2,quantile,probs=levels)
              for( qq in 1:nlevels ){
                cat("\t")
                print(paste("LEVEL ",100*levels[qq],"%: ",
                            round(qfin[qq,],4),sep=""))
                cat("\n")
              }
              sfin = as.matrix(sfin[,-(1:pc$h[[hh]]$pvc_1[rr])])
            } else {
              cat("\t")
              vn = est_native(est, "vc_1", hh, rr)
              vvec = if( is.null(vn) ){ exp(xfin[1:pc$h[[hh]]$pvc_1[rr]])
                     } else { vn }
              print(round(vvec,4))
              xfin = xfin[-(1:pc$h[[hh]]$pvc_1[rr])]
              cat("\n")
            }
          }
        }
      }
    }
  }
  if( pc$pvc_2 > 0 ){
    print("PATH VARIANCE COMPONENTS")
    cat("\n")
    for( hh in 1:pc$H ){
      if( any(pc$h[[hh]]$pvc_2 > 0) ){
        for( rr in 1:pc$h[[hh]]$Rh ){
          if( pc$h[[hh]]$pvc_2[rr] > 0 ){
            cat("\t")
            print(paste("Phenomenology: ",hh,"; Response: ",rr,sep=""))
            cat("\n")
            if( !is.null(levels) ){
              cat("\t")
              # Native (exp-scale) path variance draws from est$post; fall back to
              # the inline exp() when p_cal$est is absent.
              vn = est_native(est, "vc_2", hh, rr)
              vmat = if( is.null(vn) ){
                       as.matrix(exp(sfin[,1:pc$h[[hh]]$pvc_2[rr]]))
                     } else { vn }
              print(paste("POSTERIOR MEAN: ",round(apply(vmat,2,mean),4),
                    sep=""))
              cat("\n")
              qfin = apply(vmat,2,quantile,probs=levels)
              for( qq in 1:nlevels ){
                cat("\t")
                print(paste("LEVEL ",100*levels[qq],"%: ",
                            round(qfin[qq,],4),sep=""))
                cat("\n")
              }
              sfin = as.matrix(sfin[,-(1:pc$h[[hh]]$pvc_2[rr])])
            } else {
              cat("\t")
              vn = est_native(est, "vc_2", hh, rr)
              vvec = if( is.null(vn) ){ exp(xfin[1:pc$h[[hh]]$pvc_2[rr]])
                     } else { vn }
              print(round(vvec,4))
              xfin = xfin[-(1:pc$h[[hh]]$pvc_2[rr])]
              cat("\n")
            }
          }
        }
      }
    }
  }

  # print observational error covariance parameters
  print("OBSERVATIONAL ERROR COVARIANCE PARAMETERS")
  cat("\n")
  for( hh in 1:pc$H ){
    print(paste("Phenomenology ",hh,sep=""))
    cat("\n")
    ncpar = pc$h[[hh]]$Rh*(pc$h[[hh]]$Rh+1)/2
    if( !is.null(levels) ){
      # Native obs-error draws (variances + upper-tri correlations) from est$post;
      # fall back to the inline per-draw obs_err_native loop when est is absent.
      qfin = est_native(est, "eps", hh)
      if( is.null(qfin) ){
        qfin = NULL
        for( qq in 1:nrow(sfin) ){
          cfin = obs_err_native(as.matrix(sfin[qq,1:ncpar]),pc$h[[hh]]$Rh)
          qfin = rbind(qfin,cfin)
        }
      }
      qfin_mu = apply(as.matrix(qfin),2,mean)
      print("POSTERIOR MEAN:")
      cat("\n")
      print("Variances")
      cat("\n")
      print(round(qfin_mu[1:pc$h[[hh]]$Rh],4))
      cat("\n")
      if( pc$h[[hh]]$Rh > 1 ){
        print("Correlations")
        cat("\n")
        Corr_h = diag(1,pc$h[[hh]]$Rh)
        Corr_h[upper.tri(Corr_h)] = qfin_mu[-(1:pc$h[[hh]]$Rh)]
        print(round(Corr_h,2))
        cat("\n")
      }
      qfin = apply(as.matrix(qfin),2,quantile,probs=levels)
      sfin = as.matrix(sfin[,-(1:ncpar)])
      for( qq in 1:nlevels ){
        print("Variances")
        cat("\n")
        cat("\t")
        print(paste("LEVEL ",100*levels[qq],"%: ",
                    round(qfin[qq,1:pc$h[[hh]]$Rh],4),sep=""))
        cat("\n")
        if( pc$h[[hh]]$Rh > 1 ){
          print("Correlations")
          cat("\n")
          cat("\t")
          Corr_h = diag(1,pc$h[[hh]]$Rh)
          Corr_h[upper.tri(Corr_h)] = qfin[qq,-(1:pc$h[[hh]]$Rh)]
          print(paste("LEVEL ",100*levels[qq],"%:",sep=""))
          cat("\t")
          print(round(Corr_h,2))
          cat("\n")
        }
      }
    } else {
      # Native obs-error point from est; fall back to inline obs_err_native.
      cfin = est_native(est, "eps", hh)
      if( is.null(cfin) ){ cfin = obs_err_native(xfin[1:ncpar],pc$h[[hh]]$Rh) }
      xfin = xfin[-(1:ncpar)]
      print("Variances")
      cat("\n")
      print(round(cfin[1:pc$h[[hh]]$Rh],4))
      cat("\n")
      if( pc$h[[hh]]$Rh > 1 ){
        print("Correlations")
        cat("\n")
        Corr_h = diag(1,pc$h[[hh]]$Rh)
        Corr_h[upper.tri(Corr_h)] = cfin[-(1:pc$h[[hh]]$Rh)]
        print(round(Corr_h,2))
        cat("\n")
      }
    }
  }

  if( pc$nsource > 0 && pc$iPrior ){
    # print FGSN prior parameters
    print("FGSN PRIOR PARAMETERS")
    cat("\n")
    if( !is.null(levels) ){
      # Native FGSN draws (Alpha identity, LambdaSq exp, Omega identity) from
      # est$post; fall back to the inline cbind when p_cal$est is absent.
      cfin = est_native(est, "fgsn")
      if( is.null(cfin) ){
        cfin = cbind(sfin[,1],exp(sfin[,2]),sfin[,3:pc$p_fgsn])
      }
      qfin_mu = apply(as.matrix(cfin),2,mean)
      print("POSTERIOR MEAN:")
      cat("\n")
      print(paste("Alpha = ",round(qfin_mu[1],2),sep=""))
      print(paste("Lambda squared = ",round(qfin_mu[2],2),sep=""))
      print(paste("Omega = ",round(qfin_mu[-(1:2)],2),sep=""))
      cat("\n")
      qfin = apply(as.matrix(cfin),2,quantile,probs=levels)
      print("Alpha:")
      for( qq in 1:nlevels ){
        print(paste("LEVEL ",100*levels[qq],"%: ",
                    round(qfin[qq,1],2),sep=""))
        cat("\n")
      }
      print("Lambda squared:")
      for( qq in 1:nlevels ){
        print(paste("LEVEL ",100*levels[qq],"%: ",
                    round(qfin[qq,2],2),sep=""))
        cat("\n")
      }
      print("Omega:")
      for( qq in 1:nlevels ){
        print(paste("LEVEL ",100*levels[qq],"%: ",
                    round(qfin[qq,-(1:2)],2),sep=""))
        cat("\n")
      }
      sfin = as.matrix(sfin[,-(1:pc$p_fgsn)])
    } else {
      # Native FGSN point (Alpha, LambdaSq=exp, Omega) from est; fall back inline.
      fn = est_native(est, "fgsn")
      if( is.null(fn) ){ fn = c(xfin[1],exp(xfin[2]),xfin[3:pc$p_fgsn]) }
      print(paste("Alpha = ",round(fn[1],2),sep=""))
      print(paste("Lambda squared = ",round(fn[2],2),sep=""))
      print(paste("Omega = ",round(fn[-(1:2)],2),sep=""))
      xfin = xfin[-(1:pc$p_fgsn)]
      cat("\n")
    }
  }

  if( pc$p_A > 0 && pc$iPrior ){
    # print scale parameters for variance component priors
    print("VARIANCE COMPONENT PRIOR SCALE PARAMETERS")
    cat("\n")
    ipvc_1 = FALSE; ipvc_2 = FALSE;
    if( pc$pvc_1 > 0 ){ ipvc_1 = TRUE }
    if( pc$pvc_2 > 0 ){ ipvc_2 = TRUE }
    for( hh in 1:pc$H ){
      if( (ipvc_1 && any(pc$h[[hh]]$pvc_1 > 0)) ||
          (ipvc_2 && any(pc$h[[hh]]$pvc_2 > 0)) ){
        for( rr in 1:pc$h[[hh]]$Rh ){
          if( (ipvc_1 && pc$h[[hh]]$pvc_1[rr] > 0) ||
              (ipvc_2 && pc$h[[hh]]$pvc_2[rr] > 0) ){
            cat("\t")
            print(paste("Phenomenology: ",hh,"; Response: ",rr,
                  sep=""))
            cat("\n")
            if( !is.null(levels) ){
              cat("\t")
              # Native (exp-scale) VC-prior-scale draws from est$post; fall back to
              # the inline exp() when p_cal$est is absent.
              an = est_native(est, "A", hh, rr)
              avec = if( is.null(an) ){ exp(sfin[,1]) } else { an[,1] }
              print(paste("POSTERIOR MEAN: ",
                          round(mean(avec),2),sep=""))
              cat("\n")
              qfin = quantile(avec,probs=levels)
              for( qq in 1:nlevels ){
                cat("\t")
                print(paste("LEVEL ",100*levels[qq],"%: ",
                      round(qfin[qq],2),sep=""))
                cat("\n")
              }
              sfin = as.matrix(sfin[,-1])
            } else {
              cat("\t")
              an = est_native(est, "A", hh, rr)
              print(round(if( is.null(an) ){ exp(xfin[1]) } else { an },2))
              xfin = xfin[-1]
              cat("\n")
            }
          }
        }
      }
    }
  }
  return(pc)
}
