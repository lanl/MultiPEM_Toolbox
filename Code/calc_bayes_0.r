########################################################################
#                                                                      #
# This file contains code for maximizing and sampling the log-         #
# posterior of the new event parameters based on new event data, where #
# the forward and error model parameters are fixed at values           #
# pre-estimated from the calibration data.                             #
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

calc_bayes_0 = function(p_cal,gdir,adir,nst=10,nburn=10000,nmcmc=20000,
                        nthin=1,ncor_map=1,ncor_mc=1,igrad=TRUE,
                        igrck_pr=TRUE,igrck_po=TRUE,bfgs=TRUE,
                        itpr=FALSE,fpr_t=NULL,fgpr_t=NULL,imcmc="FME",
                        pl="multicore",ncor_smc=NULL,lb_smc=NULL,
                        ub_smc=NULL,smc_widen=TRUE,smc_ess=0.5,t_cal=NULL,nuts_metric="dense",
                        nuts_warmstart="auto")
{
  #
  # FUNCTION INPUTS
  #

  # p_cal: environment storing all objects needed in characterization
  #        calculations
  # gdir: directory for general subroutines
  # adir: directory for application subroutines
  # nst: number of starting values for MAP optimization
  # nburn: number of MCMC burn-in samples (per imputation)
  # nmcmc: number of MCMC production samples (per imputation)
  # nthin: posterior sample thinning rate (per imputation)
  # ncor_map: number of cores for MAP optimization
  # ncor_mc: number of cores for parallel MCMC chains or multiple
  #          imputation
  # igrad: forward model gradients provided (TRUE/FALSE)
  # igrck_pr: Prior distribution gradient check (TRUE/FALSE)
  # igrck_po: Posterior distribution gradient check (TRUE/FALSE)
  # bfgs: MAP optimization uses BFGS methods (TRUE/FALSE)
  # itpr: prior distributions provided for new event
  #       parameters (TRUE/FALSE)
  # fpr_t: location of functions computing log-prior density for
  #        new event parameters
  # fgpr_t: location of functions computing gradients of log-prior
  #         density for new event parameters
  # imcmc: MCMC algorithm (current options:  "RAM", "FME", "NUTS",
  #                                          "SMC")
  # pl: strategy for running parallel jobs (see help for plan()
  #     function in future package)
  # ncor_smc: number of cores for inner parallelism of SMC algorithm
  # lb_smc: optional lower clamps (NATIVE/reporting scale) on the SMC initial
  #     seed for the new-event parameters; NULL leaves each parameter seeded
  #     over its full native support (bounded) or MAP +/- k*sd (unbounded)
  # ub_smc: optional upper clamps (NATIVE/reporting scale) on the SMC initial seed
  # smc_widen: if TRUE (default), a post-seed check grows the initial seed on
  #     unbounded / half-bounded OPEN directions when the posterior extends past
  #     the default coverage (bounded directions are never widened, so the
  #     optimization-scale boundary pile-up cannot recur)
  # smc_ess: SMC adaptive-tempering target ESS fraction (default 0.5 = the
  #     standard ESS = N/2 per step). Smaller values take larger, fewer tempering
  #     steps (faster, with more per-step weight degeneracy recovered by the
  #     rejuvenation sweeps); larger values are gentler and slower
  # t_cal: object used if bounds supplied to MLE optimization
  # nuts_metric: NUTS mass-matrix type, "dense" (Stan dense_e, default) or
  #     "diag" (Stan diag_e). Dense adapts a full covariance metric that
  #     captures posterior correlations and shortens trajectories on correlated
  #     targets; diag adapts only per-parameter scales. Ignored unless
  #     imcmc == "NUTS".
  # nuts_warmstart: dense-metric warm-start seed (quality-neutral warmup
  #     speedup). "auto" (default) uses ./metric_0.RData if present, else runs a
  #     pilot; "pilot" always runs the pilot; "none" cold-starts; a file path
  #     loads that metric (falling back to pilot if missing/wrong-dim). Applies
  #     to the single-target (nimp==1) NUTS path; a run with enough warmup
  #     auto-saves ./metric_0.RData (distinct from the calibration stack's
  #     metric.RData) for reuse.

  #
  # END FUNCTION INPUTS
  #

  #   
  # SOURCE SUPPORTING R FUNCTIONS
  #     

  # diagnostics: parameter labels, conditioning report (MAP information),
  # and MCMC convergence (R-hat/ESS) reporting
  source(paste(gdir,"/param_blocks.r",sep=""),local=TRUE)
  source(paste(gdir,"/native_scale.r",sep=""),local=TRUE)
  source(paste(gdir,"/extract_estimates.r",sep=""),local=TRUE)
  source(paste(gdir,"/param_labels.r",sep=""),local=TRUE)
  source(paste(gdir,"/conditioning_report.r",sep=""),local=TRUE)
  source(paste(gdir,"/mcmc_convergence.r",sep=""),local=TRUE)

  if( !exists("obs_info_0",where=p_cal,inherits=FALSE) ){
    # R function to calculate observed information matrix
    source(paste(gdir,"/observed_information_0.r",sep=""),local=TRUE)
    p_cal$obs_info_0 = obs_info_0
  }

  #   
  # END SOURCE SUPPORTING R FUNCTIONS
  #

  #
  # BAYESIAN ANALYSIS
  #

  if( itpr ){
    # prior distributions for new event parameters
    if( is.null(fpr_t) ){
      source(paste(adir,"/lp_0.r",sep=""),local=TRUE)
    } else { source(fpr_t,local=TRUE) }
    if( "lp_theta0" %in% names(p_cal) ){
      ufn = p_cal$lp_theta0$f
      eval(parse(text=paste("p_cal$flp$",ufn," = ",ufn,sep="")))
    }
    # gradients
    if( igrad ){
      if( is.null(fgpr_t) ){
        source(paste(adir,"/glp_0.r",sep=""),local=TRUE)
      } else { source(fgpr_t,local=TRUE) }
      if( "lp_theta0" %in% names(p_cal) ){
        ugn = p_cal$lp_theta0$g
        eval(parse(text=paste("p_cal$glp$",ugn," = ",ugn,sep="")))
      }
    }
  }

  # starting values for parameters in MAP optimization
  tlb = p_cal$theta0_bounds[,1]
  tub = p_cal$theta0_bounds[,2]
  Xst = matrix(p_cal$est$mle_0$opt,nrow=1)
  if( nst != nrow(p_cal$Xst) ){ nst = nrow(p_cal$Xst) }
  if( nst > 1 ){ Xst = rbind(Xst,p_cal$Xst[2:nst,,drop=FALSE]) }

  # Source log-prior and gradient of the log-prior
  source(paste(gdir,"/log_prior_0.r",sep=""),local=TRUE)
  if( igrad ){ source(paste(gdir,"/glog_prior_0.r",sep=""),local=TRUE) }

  # Attach prior functions needed for Bayesian computation
  if( !igrad ){ glprior_0 = NULL }
  p_cal$lprior_0 = lprior_0; p_cal$glprior_0 = glprior_0;

  # Source log-posterior and gradient of the log-posterior
  source(paste(gdir,"/log_posterior_0.r",sep=""),local=TRUE)
  if( igrad ){
    source(paste(gdir,"/glog_posterior_0.r",sep=""),local=TRUE)
  }

  # Attach posterior functions needed for Bayesian computation
  if( !igrad ){ glpost_0 = NULL }
  p_cal$lpost_0 = lpost_0; p_cal$glpost_0 = glpost_0;

  # Maximize log posterior to find MAP estimate
  p_cal$tlb = tlb; p_cal$tub = tub;
  for( ii in 1:nst ){
    xst = Xst[ii,]
    while( is.infinite(lpost_0(xst, pc=p_cal)) ){
      xst = calc_xst(p_cal,t_cal)
    }
    Xst[ii,] = xst
  }
  p_cal$calc_xst = calc_xst
  # parallel optimization using R package "future"
  require(doFuture)
  if( ncor_map == 1 ){ pl = "sequential"; plan(pl);
  } else {
    if( ncor_map > nst ){ ncor_map = nst }
    if( pl != "sequential" ){ plan(pl,workers=ncor_map)
    } else { plan(pl) }
  }
  cmax = -Inf
  ptm = proc.time()
  fCatch = foreach( qq = 1:nst ) %dofuture% {
             lpo_opt(Xst[qq,],bfgs,p_cal,t_cal)
           } %seed% TRUE
  plan(sequential)
  print("Run time:")
  print(proc.time() - ptm)
  cat("\n")
  Mlp = NULL
  for( qq in 1:nst ){
    if( is(fCatch[[qq]]$value,"list") ){
      Map = fCatch[[qq]]$value
      Mlp = c(Mlp,Map$value)
    } else { Mlp = c(Mlp,-Inf) }
  }
  imax = which( Mlp == max(Mlp) ); imax = imax[1];
  if( Mlp[imax] > cmax ){
    cmax = Mlp[imax]
    map = fCatch[[imax]]$value
  }
  qq = 0; irel_tol = 0;
  while( qq <= 5 ){
    cmax = map$value
    if( bfgs ){
      if( p_cal$opt_B ){
        map = optim(map$par, fn=lpost_0, gr=glpost_0, pc=p_cal,
                    method="L-BFGS-B",
                    lower=tlb, upper=tub,
                    control=list(fnscale = -1,maxit=1000))
      } else {
        map = optim(map$par, fn=lpost_0, gr=glpost_0, pc=p_cal,
                    method="BFGS",
                    control=list(fnscale = -1,maxit=1000))
      }
    } else {
      if( p_cal$opt_B ){
        map = optim(map$par, fn=lpost_0, pc=p_cal,
                    lower=tlb, upper=tub,
                    control=list(fnscale = -1,maxit=10000))
      } else {
        map = optim(map$par, fn=lpost_0, pc=p_cal,
                    control=list(fnscale = -1,maxit=10000))
      }
    }
    rel_tol = abs(map$value - cmax)/abs(cmax)
    if( rel_tol <= 1.e-8 ){ irel_tol = irel_tol+1
    } else { qq = qq+1 }
    if( irel_tol == 2 ){ break }
  }
  # Conditioning report at the new-event MAP (diagnostic only; fires for every
  # backend, including NUTS/SMC where no proposal Hessian is otherwise formed).
  # glpost_0 is NULL under igrad=FALSE, in which case lpost_0 is used. Computed
  # in the unconstrained optimization space.
  if( exists("report_optimum_conditioning") ){
    report_optimum_conditioning(map$par, p_cal,
                                grad_fn=p_cal$glpost_0,
                                obj_fn=p_cal$lpost_0,
                                label="MAP information (new-event)",
                                labels_fn=if(exists("make_param_labels_0"))
                                            make_param_labels_0 else NULL)
  }
  if( imcmc %in% c("RAM","FME") ){
    # inverse Hessian for starting proposal distribution in
    # adaptive MCMC
    if( bfgs ){
      if( p_cal$opt_B ){
        map = optim(map$par, fn=lpost_0, gr=glpost_0, pc=p_cal,
                    method="L-BFGS-B",
                    lower=tlb, upper=tub,
                    control=list(fnscale = -1,maxit=1000),
                    hessian=TRUE)
      } else {
        map = optim(map$par, fn=lpost_0, gr=glpost_0, pc=p_cal,
                    method="BFGS",
                    control=list(fnscale = -1,maxit=1000),
                    hessian=TRUE)
      }
    } else {
      if( p_cal$opt_B ){
        map = optim(map$par, fn=lpost_0, pc=p_cal,
                    lower=tlb, upper=tub,
                    control=list(fnscale = -1,maxit=10000),
                    hessian=TRUE)
      } else {
        map = optim(map$par, fn=lpost_0, pc=p_cal,
                    control=list(fnscale = -1,maxit=10000),
                    hessian=TRUE)
      }
    }
    if( p_cal$opt_B ){
      if( is.null(t_cal) ){
        stop("List t_cal must be provided for bounded optimization.")
      }
      p_cal = p_cal$obs_info_0(p_cal, map, imle=FALSE, t_cal=t_cal)
    } else { p_cal = p_cal$obs_info_0(p_cal, map, imle=FALSE) }
    lambda = (2.38)^2/p_cal$ntheta0
    p_cal$IHess = lambda*p_cal$IHess
  }

  # Print convergence status of log-posterior optimization
  print("MAP CONVERGENCE STATUS")
  cat("\n")
  print(map$convergence)
  print(irel_tol)

  # Additional information if convergence obtained
  if( map$convergence == 0 ){
    # Grouped both-scale (optimization + native) extraction of the event MAP
    # (stage-2 key est$map_0 so it does not overwrite the stage-1 est$map).
    p_cal$est$map_0 = tryCatch(extract_estimates(map$par, p_cal, "event"),
                               error=function(e){
                                 warning("extract_estimates (event MAP est$map_0) failed: ", conditionMessage(e), call.=FALSE)
                                 NULL
                               })
    # Print MAP
    print("MAXIMUM A POSTERIORI SUMMARY")
    cat("\n")
    # Indicator of prior distribution parameters
    p_cal$iPrior = TRUE
    p_cal = p_cal$print_ss_0(map$par, p_cal)
  }

  # Set up unbounded parameters for posterior sampling
  if( p_cal$opt_B ){
    if( is.null(t_cal) ){
      stop("List t_cal must be provided for bounded optimization.")
    }
    p_cal$itheta0_bounds = t_cal$itheta0_bounds
    map$par = p_cal$inv_transform(map$par,pc=p_cal)
    if( exists("itransform",where=p_cal,inherits=FALSE) ){
      if( p_cal$itransform ){
        map$par = p_cal$inv_tau(map$par,pc=p_cal)
      }
    }
  }

  # Check log-prior gradient calculations
  if( igrck_pr && igrad ){
    # numerical differentiation package
    require(numDeriv)
    print("CHECK LOG-PRIOR GRADIENTS")
    cat("\n")
    xnom = unname(map$par)
    Catch = p_cal$tryCatch.W.E(glprior_0(xnom,p_cal))
    if( is(Catch$value,"numeric") ){ glpr_0_nom = Catch$value
    } else {
      glpr_0_nom = NaN
      print("Error computing analytic gradient at MAP.")
    }
    Catch = p_cal$tryCatch.W.E(grad(lprior_0, xnom,
                                    method.args=list(r=6),pc=p_cal))
    if( is(Catch$value,"numeric") ){ glpr_0_nom_num = Catch$value
    } else {
      glpr_0_nom_num = NaN
      print("Error computing numerical gradient at MAP.")
    }
    diff <- glpr_0_nom - glpr_0_nom_num
    print("Analytic gradient")
    print(glpr_0_nom)
    print("Numerical gradient")
    print(glpr_0_nom_num)
    print("Difference")
    print(c(min(diff),max(diff)))
    cat("\n")

    nsamp = 5
    qq = 1
    while( qq <= nsamp ){
      xx = xnom + rnorm(p_cal$ntheta0,mean=0,sd=0.1)
      Catch = p_cal$tryCatch.W.E(glprior_0(xx,p_cal))
      if( is(Catch$value,"numeric") ){ glpr_0_xx = Catch$value
      } else { next }
      Catch = p_cal$tryCatch.W.E(grad(lprior_0, xx,
                                      method.args=list(r=6),pc=p_cal))
      if( is(Catch$value,"numeric") ){
        qq = qq+1
        glpr_0_xx_num = Catch$value
      } else { next }
      diff <- glpr_0_xx - glpr_0_xx_num
      print("Analytic gradient")
      print(glpr_0_xx)
      print("Numerical gradient")
      print(glpr_0_xx_num)
      print("Difference")
      print(c(min(diff),max(diff)))
      cat("\n")
    }
  }

  # Check log-posterior gradient calculations
  if( igrck_po && igrad ){
    # numerical differentiation package
    require(numDeriv)
    print("CHECK LOG-POSTERIOR GRADIENTS")
    cat("\n")
    xnom = unname(map$par)
    Catch = p_cal$tryCatch.W.E(glpost_0(xnom,p_cal))
    if( is(Catch$value,"numeric") ){ glpo_0_nom = Catch$value
    } else {
      glpo_0_nom = NaN
      print("Error computing analytic gradient at MAP.")
    }
    Catch = p_cal$tryCatch.W.E(grad(lpost_0, xnom,
                                    method.args=list(r=6),pc=p_cal))
    if( is(Catch$value,"numeric") ){ glpo_0_nom_num = Catch$value
    } else {
      glpo_0_nom_num = NaN
      print("Error computing numerical gradient at MAP.")
    }
    diff <- glpo_0_nom - glpo_0_nom_num
    print("Analytic gradient")
    print(glpo_0_nom)
    print("Numerical gradient")
    print(glpo_0_nom_num)
    print("Difference")
    print(c(min(diff),max(diff)))
    cat("\n")

    nsamp = 5
    qq = 1
    while( qq <= nsamp ){
      xx = xnom + rnorm(p_cal$ntheta0,mean=0,sd=0.1)
      Catch = p_cal$tryCatch.W.E(glpost_0(xx,p_cal))
      if( is(Catch$value,"numeric") ){ glpo_0_xx = Catch$value
      } else { next }
      Catch = p_cal$tryCatch.W.E(grad(lpost_0, xx,
                                      method.args=list(r=6),pc=p_cal))
      if( is(Catch$value,"numeric") ){
        qq = qq+1
        glpo_0_xx_num = Catch$value
      } else { next }
      diff <- glpo_0_xx - glpo_0_xx_num
      print("Analytic gradient")
      print(glpo_0_xx)
      print("Numerical gradient")
      print(glpo_0_xx_num)
      print("Difference")
      print(c(min(diff),max(diff)))
      cat("\n")
    }
  }

  # number of multiple imputation samples
  # if nimp = 1, MLE used
  nimp = p_cal$nimp

  if (imcmc == "RAM"){
    # Robust Adaptive Metropolis sampling
    # parallel chains using R package "future"
    require(doFuture)
    # using R package "adaptMCMC"
    require(adaptMCMC)
    if( ncor_mc == 1 ){ pl = "sequential"; plan(pl);
    } else {
      if( ncor_mc > nimp && nimp > 1 ){ ncor_mc = nimp }
      if( pl != "sequential" ){ plan(pl,workers=ncor_mc)
      } else { plan(pl) }
    }
    if( nimp == 1 ){
      xi = NULL
      if( ncor_mc > 1 ){
        eps = 0.001
        for (qq in 1:ncor_mc){
          xi = rbind(xi, map$par*(1+runif(p_cal$ntheta0,-eps,eps)))
        }
      } else { xi = rbind(xi, map$par) }
      si = sample(10000,ncor_mc)
      ptm = proc.time()
      IHess_mat = as.matrix(p_cal$IHess)
      fram = lapply(1:ncor_mc, function(qq) { future(MCMC(lpost_0,
                               nburn+round(nmcmc/ncor_mc),init=xi[qq,],
                               scale = IHess_mat,
                               acc.rate=0.234,showProgressBar=FALSE,
                               pc=p_cal),seed=si[qq]) })
      ram = lapply(fram,value)
      plan(sequential)
      print("Run time:")
      print(proc.time() - ptm)
      cat("\n")
      # acceptance rate
      print("ACCEPTANCE RATES:")
      cat("\n")
      for( qq in 1:ncor_mc ){
        print(paste("Core ",qq,": ",ram[[qq]]$acceptance.rate,sep=""))
      }
      cat("\n")
      # extract post-burnin posterior samples
      mpi = NULL
      for (qq in 1:ncor_mc){
        tmpi = ram[[qq]]$samples
        mpi = rbind(mpi,as.matrix(tmpi[-(1:nburn),]))
      }
    } else {
      xi = NULL
      eps = 0.001
      for( qq in 1:nimp ){
        xi = rbind(xi, map$par*(1+runif(p_cal$ntheta0,-eps,eps)))
      }
      ptm = proc.time()
      IHess_mat = as.matrix(p_cal$IHess)
      fram = foreach( qq = 1:nimp ) %dofuture% {
               q_cal = p_cal$pc_0(p_cal$est$post$opt[p_cal$imp_samp[qq], ], p_cal)
               # Per-imputation fault isolation: one imputation's chain failing
               # must not abort the whole multiple-imputation run.
               tryCatch(
                 MCMC(lpost_0,nburn+nmcmc,init=xi[qq,],
                      scale = IHess_mat,
                      acc.rate=0.234,showProgressBar=FALSE,
                      pc=q_cal),
                 error = function(e){
                   message(sprintf("[ram] imputation %d failed (%s); excluded.",
                                   qq, conditionMessage(e)))
                   NULL
                 })
             } %seed% TRUE
      plan(sequential)
      ram_ok = !vapply(fram, is.null, logical(1))
      if( !any(ram_ok) ){
        stop(paste("All ",nimp," RAM imputation(s) failed; cannot assemble a ",
                   "posterior.",sep=""))
      }
      if( any(!ram_ok) ){
        warning(sprintf("RAM: %d of %d imputation(s) failed and were excluded from the posterior.",
                        sum(!ram_ok), nimp), call.=FALSE)
        cat(sprintf("\n[ram] %d of %d imputation(s) failed and were excluded from the posterior.\n\n",
                    sum(!ram_ok), nimp))
      }
      imp_use = which(ram_ok)
      print("Run time:")
      print(proc.time() - ptm)
      cat("\n")
      # acceptance rate
      print("ACCEPTANCE RATES:")
      cat("\n")
      for( qq in imp_use ){
        print(paste("Imputation ",qq,": ",
                    fram[[qq]]$acceptance.rate,sep=""))
      }
      cat("\n")
      # extract post-burnin posterior samples
      mpi = NULL
      ipi = seq(1,nmcmc,by=nthin)
      for (qq in imp_use){
        tmpi = fram[[qq]]$samples
        tmpi = as.matrix(tmpi[-(1:nburn),])
        # thin posterior samples
        tmpi = tmpi[ipi,,drop=FALSE]
        mpi = rbind(mpi,tmpi)
      }
    }
  }
  if (imcmc == "FME"){
    # Constrained MCMC Sampler
    # parallel chains using R package "future"
    require(doFuture)
    # using R package "FME"
    require(FME)
    if( ncor_mc == 1 ){ pl = "sequential"; plan(pl);
    } else {
      if( ncor_mc > nimp && nimp > 1 ){ ncor_mc = nimp }
      if( pl != "sequential" ){ plan(pl,workers=ncor_mc)
      } else { plan(pl) }
    }
    if( nimp == 1 ){
      xi = NULL
      if( ncor_mc > 1 ){
        eps = 0.001
        for (qq in 1:ncor_mc){
          xi = rbind(xi, map$par*(1+runif(p_cal$ntheta0,-eps,eps)))
        }
      } else { xi = rbind(xi, map$par) }
      si = sample(10000,ncor_mc)
      ll_0_mod = function(x, pc=p_cal){ -2*pc$ll_0(x, pc) }
      lprior_0_mod = function(x, pc=p_cal){ -2*pc$lprior_0(x, pc) }
      ptm = proc.time()
      IHess_mat = as.matrix(p_cal$IHess)
      ffme = lapply(1:ncor_mc, function(qq) { future(modMCMC(
                            ll_0_mod,xi[qq,],pc=p_cal,
                            jump=IHess_mat,
                            lower=rep(-Inf,p_cal$ntheta0),
                            upper=rep(Inf,p_cal$ntheta0),
                            prior=lprior_0_mod,
                            niter=nburn+round(nmcmc/ncor_mc),
                            burninlength=nburn,updatecov=100,ntrydr=2,
                            verbose=FALSE),seed=si[qq]) })
      fme = lapply(ffme,value)
      plan(sequential)
      print("Run time:")
      print(proc.time() - ptm)
      cat("\n")
      # acceptance rate
      print("ACCEPTANCE RATES:")
      cat("\n")
      for( qq in 1:ncor_mc ){
        print(paste("Core ",qq,": ",fme[[qq]]$naccepted/
                                    (nburn+round(nmcmc/ncor_mc)),
                    sep=""))
      }
      cat("\n")
      # extract post-burnin posterior samples
      mpi = NULL
      for (qq in 1:ncor_mc){
        tmpi = fme[[qq]]$pars
        mpi = rbind(mpi,tmpi)
      }
      if (is.vector(mpi)) { mpi = matrix(mpi,ncol=1) }
    } else {
      xi = NULL
      eps = 0.001
      for( qq in 1:nimp ){
        xi = rbind(xi, map$par*(1+runif(p_cal$ntheta0,-eps,eps)))
      }
      ll_0_mod = function(x, pc=p_cal){ -2*pc$ll_0(x, pc) }
      lprior_0_mod = function(x, pc=p_cal){ -2*pc$lprior_0(x, pc) }
      ptm = proc.time()
      IHess_mat = as.matrix(p_cal$IHess)
      fme = foreach( qq = 1:nimp ) %dofuture% {
              q_cal = p_cal$pc_0(p_cal$est$post$opt[p_cal$imp_samp[qq], ], p_cal)
              # Per-imputation fault isolation: one imputation's chain failing
              # must not abort the whole multiple-imputation run.
              tryCatch(
                modMCMC(ll_0_mod,xi[qq,],pc=q_cal,
                        jump=IHess_mat,
                        lower=rep(-Inf,p_cal$ntheta0),
                        upper=rep(Inf,p_cal$ntheta0),
                        prior=lprior_0_mod,
                        niter=nburn+nmcmc,
                        burninlength=nburn,updatecov=100,ntrydr=2,
                        verbose=FALSE),
                error = function(e){
                  message(sprintf("[fme] imputation %d failed (%s); excluded.",
                                  qq, conditionMessage(e)))
                  NULL
                })
            } %seed% TRUE
      plan(sequential)
      fme_ok = !vapply(fme, is.null, logical(1))
      if( !any(fme_ok) ){
        stop(paste("All ",nimp," FME imputation(s) failed; cannot assemble a ",
                   "posterior.",sep=""))
      }
      if( any(!fme_ok) ){
        warning(sprintf("FME: %d of %d imputation(s) failed and were excluded from the posterior.",
                        sum(!fme_ok), nimp), call.=FALSE)
        cat(sprintf("\n[fme] %d of %d imputation(s) failed and were excluded from the posterior.\n\n",
                    sum(!fme_ok), nimp))
      }
      imp_use = which(fme_ok)
      print("Run time:")
      print(proc.time() - ptm)
      cat("\n")
      # acceptance rate
      print("ACCEPTANCE RATES:")
      cat("\n")
      for( qq in imp_use ){
        print(paste("Imputation ",qq,": ",fme[[qq]]$naccepted/
                    (nburn+nmcmc),sep=""))
      }
      cat("\n")
      # extract post-burnin posterior samples
      mpi = NULL
      ipi = seq(1,nmcmc,by=nthin)
      for (qq in imp_use){
        tmpi = as.matrix(fme[[qq]]$pars)
        # thin posterior samples
        tmpi = tmpi[ipi,,drop=FALSE]
        mpi = rbind(mpi,tmpi)
      }
    }
  }
  if (imcmc == "NUTS"){
    # Hamiltonian Monte Carlo No-U-Turn (NUTS) sampling
    # parallel chains using R package "future"
    require(doFuture)
    # adapted R code from https://github.com/kasparmartens/NUTS
    source(paste(gdir,"/helpers.r",sep=""),local=TRUE)
    source(paste(gdir,"/nuts.r",sep=""),local=TRUE)
    # Compile/cache the C++ core with an explicit source path. helpers.r's
    # auto-locate relies on sys.frame(1)$ofile, which is empty when sourced
    # local=TRUE, so nuts_core.cpp cannot be found relative to gdir on the
    # parallel workers otherwise.
    compile_nuts_core(src=paste(gdir,"/nuts_core.cpp",sep=""))
    # Fused log-posterior value+gradient for the new-event ("_0") stack. In
    # NUTS each leapfrog leaf needs BOTH logp and grad at the same theta; the
    # fused evaluator computes them in one pass (reusing the residuals and the
    # fixed IOmega), avoiding the duplicate forward-model + residual pass.
    # make_llg_0 splices the live glog_likelihood_0.r source, so the fused
    # gradient cannot drift from it; if the anchors ever fail it returns NULL
    # and we fall back to the separate lpost_0/glpost_0 path. Attaching llg_0/
    # lpg_0 to p_cal makes them propagate into each per-imputation q_cal via
    # pc_0() below.
    source(paste(gdir,"/fused_likelihood_0.r",sep=""),local=TRUE)
    p_cal$llg_0 = make_llg_0(gdir)
    use_fused = !is.null(p_cal$llg_0)
    if( use_fused ){
      p_cal$lpg_0 = lpg_0
      lpg = function(x) p_cal$lpg_0(x, p_cal)   # list(logp=, grad=)
    } else {
      warning(paste("calc_bayes_0: fused likelihood unavailable ",
                    "(gll_0 structure changed?); using non-fused NUTS path.",
                    sep=""))
      lpg = NULL
    }
    if( ncor_mc == 1 ){ pl = "sequential"; plan(pl);
    } else {
      if( ncor_mc > nimp && nimp > 1 ){ ncor_mc = nimp }
      if( pl != "sequential" ){ plan(pl,workers=ncor_mc)
      } else { plan(pl) }
    }
    if( nimp == 1 ){
      xi = NULL
      if( ncor_mc > 1 ){
        eps = 0.001
        for (qq in 1:ncor_mc){
          xi = rbind(xi, map$par*(1+runif(p_cal$ntheta0,-eps,eps)))
        }
      } else { xi = rbind(xi, map$par) }
      si = sample(10000,ncor_mc)
      if( !igrad ){
        stop("Gradient of log-posterior must be provided.")
      }
      # Dense warm-start metric (quality-neutral warmup speedup). Sourced
      # unconditionally so the metric auto-save helper is available for "none".
      source(paste(gdir,"/nuts_warmstart.r",sep=""),local=TRUE)
      M_init = NULL
      if( nuts_metric == "dense" && !identical(nuts_warmstart,"none") ){
        M_init = tryCatch(
          resolve_warmstart_metric(nuts_warmstart, x0=map$par, d=length(map$par),
                                   lpg=lpg, f=lpost_0, grad_f=glpost_0,
                                   use_fused=use_fused, seed=si[1],
                                   metric_file="metric_0.RData"),
          error=function(e){ message("warm-start skipped: ",conditionMessage(e)); NULL })
      } else if( nuts_metric != "dense" && !identical(nuts_warmstart,"none") ){
        print("NUTS warm-start ignored (only applies to nuts_metric='dense').")
      }
      ptm = proc.time()
      if( use_fused ){
        # Fused single-callback path (one logp+grad evaluation per leaf).
        fham = lapply(1:ncor_mc, function(qq) { future(NUTS(xi[qq,],
                                 fg=lpg,
                                 n_iter=nburn+round(nmcmc/ncor_mc),
                                 warmup=nburn,metric=nuts_metric,M_init=M_init,
                                 diagnostics=TRUE,verbose=FALSE),
                                 seed=si[qq]) })
      } else {
        # Fallback: separate log-posterior value and gradient callbacks.
        fham = lapply(1:ncor_mc, function(qq) { future(NUTS(xi[qq,],
                                 f=lpost_0,grad_f=glpost_0,
                                 n_iter=nburn+round(nmcmc/ncor_mc),
                                 warmup=nburn,metric=nuts_metric,M_init=M_init,
                                 diagnostics=TRUE,verbose=FALSE),
                                 seed=si[qq]) })
      }
      ham = lapply(fham, value)
      plan(sequential)
      print("Run time:")
      print(proc.time() - ptm)
      cat("\n")
      # acceptance rate
      print("ACCEPTANCE RATES:")
      cat("\n")
      for( qq in 1:ncor_mc ){
        print(paste("Core ",qq,": ",ham[[qq]]$mean_accept,sep=""))
      }
      cat("\n")
      # divergent transitions (post-warmup): a healthy run has ~0. Nonzero
      # counts flag posterior geometry the sampler could not explore
      # reliably. max_treedepth hits (default 10) indicate the sampler is
      # terminating trajectories early (efficiency loss, not bias).
      print("DIVERGENCES:")
      cat("\n")
      ndiv_tot = 0; npost_tot = 0; nmaxtd_tot = 0
      for( qq in 1:ncor_mc ){
        dg = ham[[qq]]$diagnostics
        dg = dg[!dg$warmup,]
        npost = nrow(dg)
        ndiv = sum(dg$divergent)
        nmaxtd = sum(dg$tree_depth >= 10)
        ndiv_tot = ndiv_tot + ndiv
        npost_tot = npost_tot + npost
        nmaxtd_tot = nmaxtd_tot + nmaxtd
        print(paste("Core ",qq,": ",ndiv,"/",npost," divergent (",
                    round(100*ndiv/npost,2),"%), ",nmaxtd,
                    " max-treedepth hits",sep=""))
      }
      cat("\n")
      print(paste("TOTAL divergent: ",ndiv_tot,"/",npost_tot," (",
                  round(100*ndiv_tot/npost_tot,2),
                  "%); TOTAL max-treedepth hits: ",nmaxtd_tot,sep=""))
      cat("\n")
      # Divergence attribution (read-only, pooled across chains): locate where
      # post-warmup divergences concentrate (the funnel fingerprint). Guarded.
      if( ndiv_tot > 0 ){
        tryCatch({
          source(paste(gdir,"/nuts_diagnostics.r",sep=""),local=TRUE)
          pooled = list(
            all_draws = do.call(rbind, lapply(ham, function(h) h$all_draws)),
            diagnostics = do.call(rbind, lapply(ham, function(h) h$diagnostics)))
          blk = tryCatch(nuts_blocks_from_pcal(p_cal), error=function(e) NULL)
          print_divergence_attribution(
            divergence_attribution(pooled, blocks=blk), "pooled chains")
          cat("\n")
        }, error=function(e)
          message("divergence attribution skipped: ", conditionMessage(e)))
      }
      # extract post-burnin posterior samples
      mpi = NULL
      for (qq in 1:ncor_mc){
        tmpi = ham[[qq]]$theta
        mpi = rbind(mpi,tmpi)
      }
      if (is.vector(mpi)) { mpi = matrix(mpi,ncol=1) }
      # Auto-save the adapted dense metric (mean of per-chain inv_M) for reuse
      # as a future warm-start seed. Guarded.
      if( nuts_metric == "dense" && exists("save_nuts_metric") ){
        tryCatch({
          Ms = lapply(ham, function(h) as.matrix(h$inv_M))
          Ms = Ms[sapply(Ms, function(m) is.matrix(m) && nrow(m)==ncol(mpi))]
          if( length(Ms) > 0 ){
            Mbar = Reduce(`+`, Ms) / length(Ms)
            save_nuts_metric(Mbar, nburn, path="./metric_0.RData", imcmc="NUTS",
                             provenance=paste0(basename(getwd())))
          }
        }, error=function(e)
          message("metric auto-save skipped: ", conditionMessage(e)))
      }
    } else {
      xi = NULL
      eps = 0.001
      for( qq in 1:nimp ){
        xi = rbind(xi, map$par*(1+runif(p_cal$ntheta0,-eps,eps)))
      }
      if( !igrad ){
        stop("Gradient of log-posterior must be provided.")
      }
      ptm = proc.time()
      fham = foreach( qq = 1:nimp ) %dofuture% {
               q_cal = p_cal$pc_0(p_cal$est$post$opt[p_cal$imp_samp[qq], ], p_cal)
               q_cal$niter = nburn+nmcmc
               q_cal$warmup = nburn
               q_cal$nuts_metric = nuts_metric
               q_cal$lpost_0 = lpost_0
               q_cal$glpost_0 = glpost_0
               # NUTS is sourced local=TRUE into this calc_bayes_0 call frame,
               # but nuts_imp() is defined in the global environment (the deck
               # sources calc_bayes_0.r at top level), so nuts_imp cannot see
               # NUTS by lexical scope. Route it through q_cal, exactly as
               # lpost_0/glpost_0 above, so it reaches the parallel worker.
               q_cal$NUTS = NUTS
               # q_cal inherits llg_0/lpg_0 from p_cal via pc_0(); nuts_imp
               # uses the fused single-callback path when they are present.
               # Per-imputation fault isolation: one imputation's sampler failing
               # must not abort the whole multiple-imputation run.
               tryCatch(
                 nuts_imp(xi[qq,],q_cal),
                 error = function(e){
                   message(sprintf("[nuts] imputation %d failed (%s); excluded.",
                                   qq, conditionMessage(e)))
                   NULL
                 })
             } %seed% TRUE
      plan(sequential)
      ham_ok = !vapply(fham, is.null, logical(1))
      if( !any(ham_ok) ){
        stop(paste("All ",nimp," NUTS imputation(s) failed; cannot assemble a ",
                   "posterior.",sep=""))
      }
      if( any(!ham_ok) ){
        warning(sprintf("NUTS: %d of %d imputation(s) failed and were excluded from the posterior.",
                        sum(!ham_ok), nimp), call.=FALSE)
        cat(sprintf("\n[nuts] %d of %d imputation(s) failed and were excluded from the posterior.\n\n",
                    sum(!ham_ok), nimp))
      }
      imp_use = which(ham_ok)
      print("Run time:")
      print(proc.time() - ptm)
      cat("\n")
      # acceptance rate
      print("ACCEPTANCE RATES:")
      cat("\n")
      for( qq in imp_use ){
        print(paste("Imputation ",qq,": ",fham[[qq]]$mean_accept,
                    sep=""))
      }
      cat("\n")
      # divergent transitions (post-warmup): a healthy run has ~0. Nonzero
      # counts flag posterior geometry the sampler could not explore
      # reliably. max_treedepth hits (default 10) indicate the sampler is
      # terminating trajectories early (efficiency loss, not bias). Counts
      # use the full (unthinned) post-warmup trajectory diagnostics.
      print("DIVERGENCES:")
      cat("\n")
      ndiv_tot = 0; npost_tot = 0; nmaxtd_tot = 0
      for( qq in imp_use ){
        dg = fham[[qq]]$diagnostics
        dg = dg[!dg$warmup,]
        npost = nrow(dg)
        ndiv = sum(dg$divergent)
        nmaxtd = sum(dg$tree_depth >= 10)
        ndiv_tot = ndiv_tot + ndiv
        npost_tot = npost_tot + npost
        nmaxtd_tot = nmaxtd_tot + nmaxtd
        print(paste("Imputation ",qq,": ",ndiv,"/",npost," divergent (",
                    round(100*ndiv/npost,2),"%), ",nmaxtd,
                    " max-treedepth hits",sep=""))
      }
      cat("\n")
      print(paste("TOTAL divergent: ",ndiv_tot,"/",npost_tot," (",
                  round(100*ndiv_tot/npost_tot,2),
                  "%); TOTAL max-treedepth hits: ",nmaxtd_tot,sep=""))
      cat("\n")
      # Divergence attribution (read-only, pooled across imputations): locate
      # where post-warmup divergences concentrate (the funnel fingerprint).
      if( ndiv_tot > 0 ){
        tryCatch({
          source(paste(gdir,"/nuts_diagnostics.r",sep=""),local=TRUE)
          pooled = list(
            all_draws = do.call(rbind, lapply(fham, function(h) h$all_draws)),
            diagnostics = do.call(rbind, lapply(fham, function(h) h$diagnostics)))
          blk = tryCatch(nuts_blocks_from_pcal(p_cal), error=function(e) NULL)
          print_divergence_attribution(
            divergence_attribution(pooled, blocks=blk), "pooled imputations")
          cat("\n")
        }, error=function(e)
          message("divergence attribution skipped: ", conditionMessage(e)))
      }
      # extract post-burnin posterior samples
      mpi = NULL
      ipi = seq(1,nmcmc,by=nthin)
      for (qq in imp_use){
        tmpi = as.matrix(fham[[qq]]$theta)
        # thin posterior samples
        tmpi = tmpi[ipi,,drop=FALSE]
        mpi = rbind(mpi,tmpi)
      }
    }
  }
  if (imcmc == "SMC"){
    # Sequential Monte Carlo (SMC) sampling
    # parallel chains using R package "future"
    require(doFuture)
    # using R code modified from Jason Loeppky
    source(paste(gdir,"/pSMC-ram-mv.r",sep=""),local=TRUE)
    if( !is.null(ncor_smc) ){
      ncor_av = as.numeric(availableCores())
      if( ncor_mc > nimp ){ ncor_mc = nimp }
      if( ncor_smc >= ncor_av ){ ncor_mc = 1; ncor_smc = ncor_av; }
      ncor_tot = ncor_mc*ncor_smc
      if( ncor_tot > ncor_av ){ ncor_mc = ncor_av %/% ncor_smc }
    } else { ncor_smc = 1 }
    # Nested SMC plan: set workers only on a non-sequential level. Passing
    # workers= to a "sequential" level makes future's tweak() emit "Detected
    # unknown future arguments: 'workers'" (harmless but noisy), so leave a
    # sequential level bare.
    if( ncor_mc == 1 ){ pl_1 = "sequential"
    } else { pl_1 = tweak(pl,workers=ncor_mc) }
    if( ncor_smc == 1 ){ pl_2 = "sequential"
    } else { pl_2 = tweak(pl,workers=ncor_smc) }
    plan(list(pl_1,pl_2))
    # Build the SMC initial particle pool on a scale matched to each new-event
    # parameter's BOUND STRUCTURE, then map to the optimization scale via
    # inv_transform. A uniform box on the OPTIMIZATION scale is the wrong initial
    # distribution for a bounded parameter: the opt->native bound transform
    # saturates, so a wide opt box maps almost entirely onto the native bounds and
    # the particles (hence the posterior, under finite rejuvenation) pile up at
    # the edges. Seeding bounded parameters uniformly on the NATIVE scale removes
    # that pile-up. Widths for unbounded / half-bounded OPEN directions come from
    # the POSTERIOR proposal covariance (inverse Hessian of the log-posterior at
    # the MAP, prior-regularized) -- not the near-singular likelihood-only event
    # MLE covariance. Optional lb_smc/ub_smc clamp the seed on the NATIVE scale.
    #
    # The pool is built PER IMPUTATION (below, inside the foreach) from that
    # imputation's OWN conditioned model q_cal -- its MAP and Hessian -- not once
    # from the base p_cal: a pool mis-placed for a shifted q_cal is what collapsed
    # the particles to zero mass. The bound structure and clamps are
    # q_cal-independent, so compute them once here.
    ksd = 8
    ith = p_cal$itheta0_bounds; tb = p_cal$theta0_bounds
    is_low = (1:p_cal$ntheta0) %in% ith[[1]]   # lower-bounded (open above)
    is_up  = (1:p_cal$ntheta0) %in% ith[[2]]   # upper-bounded (open below)
    is_bth = (1:p_cal$ntheta0) %in% ith[[3]]   # both-bounded (no open side)
    is_unb = !(is_low | is_up | is_bth)        # unbounded (open both sides)
    # optional native-scale seed clamps (NULL -> no clamp)
    clb = if( is.null(lb_smc) ){ rep(-Inf,p_cal$ntheta0) } else { lb_smc }
    cub = if( is.null(ub_smc) ){ rep( Inf,p_cal$ntheta0) } else { ub_smc }
    open_hi = (is_unb | is_low) & !is.finite(cub)   # open above, un-clamped
    open_lo = (is_unb | is_up)  & !is.finite(clb)   # open below, un-clamped
    # Last-resort width fallback (base event MLE covariance) used only if a
    # per-imputation posterior Hessian is not positive definite.
    II_base = p_cal$est$mle_0$uq$II_nev_it
    if( is.null(II_base) ){ II_base = p_cal$est$mle_0$uq$II_nev_0_it }
    # Build the native-scale particle pool for one conditioned model q_cal: its MAP
    # (started from the base map$par, which is close -> converges fast; no
    # multistart) and the inverse posterior Hessian there set the per-component
    # seed centre/widths.
    build_smc_seed = function(q_cal){
      smap = optim(map$par, fn=lpost_0, gr=if(igrad){glpost_0}else{NULL}, pc=q_cal,
                   method="BFGS", control=list(fnscale=-1,maxit=1000), hessian=TRUE)
      invH = tryCatch(solve(-smap$hessian), error=function(e) NULL)
      if( is.null(invH) || any(!is.finite(diag(invH))) || any(diag(invH) <= 0) ){
        if( is.null(II_base) ){
          stop(paste("SMC seeding requires a usable new-event posterior Hessian ",
                     "or MLE covariance (II_nev_it / II_nev_0_it).",sep=""))
        }
        sdp = sqrt(diag(II_base))
        # An undefined (NA) variance gives no width for an open, un-clamped
        # direction; elsewhere the width is not used.
        undef = !is.finite(sdp)
        if( any(undef & (open_hi | open_lo)) ){
          stop(paste("SMC seeding requires finite lb_smc/ub_smc for new-event ",
                     "parameters with undefined MLE variance.",sep=""))
        }
        sdp[undef] = 1
      } else { sdp = sqrt(diag(invH)) }
      ctr = smap$par
      # native-scale uniform draws per component with coverage kv (in SDs) on the
      # open directions, mapped to the optimization scale; returns the opt-scale
      # pool and the native draws (for the widen check).
      seed_native = function(kv){
        cnat = p_cal$transform(ctr, p_cal)
        nhi  = p_cal$transform(ctr + kv*sdp, p_cal)
        nlo  = p_cal$transform(ctr - kv*sdp, p_cal)
        nat = matrix(0, p_cal$ntheta0, nmcmc)
        for( j in 1:p_cal$ntheta0 ){
          if( is_bth[j] ){               # both-bounded: native support (clamped)
            lo = max(tb[j,1], clb[j]); hi = min(tb[j,2], cub[j])
          } else if( is_low[j] ){        # lower-bounded: [bound, open above]
            lo = max(tb[j,1], clb[j])
            hi = if( is.finite(cub[j]) ){ cub[j] } else { nhi[j] }
          } else if( is_up[j] ){         # upper-bounded: [open below, bound]
            hi = min(tb[j,2], cub[j])
            lo = if( is.finite(clb[j]) ){ clb[j] } else { nlo[j] }
          } else {                       # unbounded: native == optimization scale
            lo = if( is.finite(clb[j]) ){ clb[j] } else { ctr[j]-kv[j]*sdp[j] }
            hi = if( is.finite(cub[j]) ){ cub[j] } else { ctr[j]+kv[j]*sdp[j] }
          }
          if( !is.finite(lo) || !is.finite(hi) || hi <= lo ){ lo = cnat[j]-1; hi = cnat[j]+1 }
          m = 1.e-3*(hi-lo); nat[j,] = runif(nmcmc, lo+m, hi-m)
        }
        # matrix(): apply() returns a plain vector when there is one parameter
        list(opt = matrix(apply(nat, 2, function(col) p_cal$inv_transform(col, p_cal)),
                          nrow = p_cal$ntheta0),
             nat = nat)
      }
      # Trap-safe post-seed widen: grow coverage ONLY on unbounded / half-bounded
      # OPEN directions that are not user-clamped, when the likelihood-weighted
      # mass hugs the seed's open edge. Both-bounded parameters are never widened,
      # so the optimization-scale boundary pile-up cannot recur.
      kv = rep(ksd, p_cal$ntheta0)
      seed = seed_native(kv)
      if( smc_widen && (any(open_hi) || any(open_lo)) ){
        for( it in 1:5 ){
          ll = eval_lpden(seed$opt, q_cal)[2,]
          fin = is.finite(ll); if( !any(fin) ){ break }
          w = exp(ll - max(ll[fin])); w[!is.finite(w)] = 0
          sw = sum(w); if( sw <= 0 ){ break }; w = w/sw
          grew = FALSE
          for( j in which(open_hi | open_lo) ){
            xs = seed$nat[j,]; rr = range(xs); wd = rr[2]-rr[1]
            if( open_hi[j] && sum(w[xs >= rr[2]-0.1*wd]) >= 0.2 ){ kv[j] = 1.5*kv[j]; grew = TRUE }
            if( open_lo[j] && sum(w[xs <= rr[1]+0.1*wd]) >= 0.2 ){ kv[j] = 1.5*kv[j]; grew = TRUE }
          }
          if( !grew ){ break }
          seed = seed_native(kv)
        }
      }
      seed$opt
    }
    ptm = proc.time()
    fsmc = foreach( qq = 1:nimp ) %dofuture% {
             if( nimp == 1 ){ q_cal = p_cal
             } else { q_cal = p_cal$pc_0(p_cal$est$post$opt[p_cal$imp_samp[qq], ], p_cal) }
             # Per-imputation fault isolation: a single imputation's SMC failure
             # (seed / zero-mass collapse under one calibration draw, or any error)
             # must not abort the whole multiple-imputation run. Catch it so the
             # remaining imputations still produce a posterior -- the way FME's
             # per-imputation chains tolerate individual bad proposals (they reject
             # and stay put rather than failing).
             tryCatch({
               smc_psamp = build_smc_seed(q_cal)
               SMC(N=nmcmc,M=10,nuseq_T=1,psamp=smc_psamp,pc=q_cal,ess_target=smc_ess)
             }, error = function(e){
                  message(sprintf("[smc] imputation %d failed (%s); excluded.",
                                  qq, conditionMessage(e)))
                  NULL
                })
           } %seed% TRUE
    plan(sequential)
    # Drop failed imputations. Keep the analysis alive as long as at least one
    # succeeded: a posterior assembled from the survivors is the right outcome
    # (FME produces one), not an aborted run.
    smc_ok = !vapply(fsmc, is.null, logical(1))
    if( !any(smc_ok) ){
      stop(paste("All ",nimp," SMC imputation(s) failed (each hit zero posterior ",
                 "mass or errored); cannot assemble a posterior. The event may be ",
                 "mis-specified for these calibration draws.",sep=""))
    }
    if( any(!smc_ok) ){
      warning(sprintf("SMC: %d of %d imputation(s) failed and were excluded from the posterior.",
                      sum(!smc_ok), nimp), call.=FALSE)
      cat(sprintf("\n[smc] %d of %d imputation(s) failed and were excluded from the posterior.\n\n",
                  sum(!smc_ok), nimp))
    }
    imp_use = which(smc_ok)
    print("Run time:")
    print(proc.time() - ptm)
    cat("\n")
    # acceptance rate
    print("ACCEPTANCE RATES:")
    cat("\n")
    for( qq in imp_use ){
      print(paste("Imputation ",qq,": ",fsmc[[qq]]$acr,sep=""))
    }
    cat("\n")
    # extract post-burnin posterior samples
    mpi = NULL
    ipi = seq(1,nmcmc,by=nthin)
    for (qq in imp_use){
      tmpi = as.matrix(fsmc[[qq]]$sample)
      # thin posterior samples
      tmpi = tmpi[ipi,,drop=FALSE]
      mpi = rbind(mpi,tmpi)
    }
  }

  # MCMC convergence report. Three cases:
  #  - nimp==1 RAM/FME/NUTS: genuine parallel chains -> cross-chain R-hat/ESS.
  #  - nimp>1 RAM/FME/NUTS: each imputation is a DIFFERENT target (conditioned on
  #    a different calibration draw), so cross-chain R-hat is not meaningful;
  #    report within-chain split-R-hat/ESS per imputation instead.
  #  - SMC: particle sampler, no Markov chain -> N/A.
  # Guarded so it can never abort the run.
  if( exists("report_convergence") ){
    tryCatch({
      labs = tryCatch(make_param_labels_0(p_cal, target=ncol(mpi)),
                      error=function(e) NULL)
      if( imcmc == "SMC" ){
        report_convergence(list(), labs, kind="smc")
      } else if( imcmc %in% c("RAM","FME","NUTS") && nimp == 1 ){
        cl = NULL
        if( imcmc == "RAM" ){
          cl = lapply(1:ncor_mc, function(qq)
                 as.matrix(ram[[qq]]$samples[-(1:nburn),,drop=FALSE]))
        } else if( imcmc == "FME" ){
          cl = lapply(1:ncor_mc, function(qq) as.matrix(fme[[qq]]$pars))
        } else if( imcmc == "NUTS" ){
          cl = lapply(1:ncor_mc, function(qq) as.matrix(ham[[qq]]$theta))
        }
        report_convergence(cl, labs, kind="cross-chain")
      } else if( imcmc %in% c("RAM","FME","NUTS") && nimp > 1 ){
        # one single-chain-per-imputation object; report split diag per imputation
        src = if( imcmc == "RAM" ) fram else if( imcmc == "FME" ) fme else fham
        cat("\nMCMC CONVERGENCE (within-chain split-R-hat / ESS, per imputation)\n")
        for( qq in imp_use ){
          ch = tryCatch(as.matrix(src[[qq]]$samples), error=function(e) NULL)
          if( is.null(ch) ) ch = tryCatch(as.matrix(src[[qq]]$pars), error=function(e) NULL)
          if( is.null(ch) ) ch = tryCatch(as.matrix(src[[qq]]$theta), error=function(e) NULL)
          if( is.null(ch) ) next
          sd = split_rhat_ess(ch)
          cat(sprintf("  imputation %d: max R-hat=%.2f, min bulk-ESS=%.0f\n",
                      qq, max(sd$rhat,na.rm=TRUE), min(sd$ess_bulk,na.rm=TRUE)))
        }
      }
      cat("\n")
    }, error=function(e)
      message("convergence report skipped: ", conditionMessage(e)))
  }

  # Store the event posterior on both scales (stage-2 key est$post_0 so it does
  # not overwrite the stage-1 calibration est$post).
  p_cal$est$post_0 = tryCatch(extract_samples(mpi, p_cal, "event"),
                              error=function(e){
                                warning("extract_samples (event posterior est$post_0) failed: ", conditionMessage(e), call.=FALSE)
                                NULL
                              })

  # Print posterior summary statistics
  print("POSTERIOR SUMMARY")
  cat("\n")
  # Indicator of prior distribution parameters
  p_cal$iPrior = TRUE
  p_cal = p_cal$print_ss_0(mpi,p_cal,
                           levels=c(0.025,0.05,0.5,0.95,0.975))

  #
  # END BAYESIAN ANALYSIS
  #

  # Drop the transient parallel-sampling future objects from this frame before
  # returning. The prior/likelihood closures attached to p_cal (p_cal$flp,
  # p_cal$ll_0, ...) are sourced into this frame and close over it, so a
  # retained future() object here would be serialized into the saved workspace
  # and drag in future's captured globals (e.g. Matrix S4 method tables),
  # producing a spurious "'package:...' may not be available when loading"
  # warning on save.image().
  for( .fobj in ls() ){
    .fval = tryCatch(get(.fobj, inherits=FALSE), error=function(e) NULL)
    if( inherits(.fval,"Future") ||
        (is.list(.fval) && length(.fval) && inherits(.fval[[1]],"Future")) ){
      rm(list=.fobj)
    }
  }
  if( exists(".fobj", inherits=FALSE) ){ rm(.fobj) }
  if( exists(".fval", inherits=FALSE) ){ rm(.fval) }

  return(p_cal)
}

calc_xst = function(p_cal,t_cal)
{
  xst = runif(p_cal$ntheta0, min=-2, max=2)
  tlb = p_cal$theta0_bounds[,1]
  tub = p_cal$theta0_bounds[,2]
  itheta0_bounds = vector("list",3)
  if( exists("itheta0_bounds",where=p_cal,inherits=FALSE) ){
    itheta0_bounds=p_cal$itheta0_bounds
  } else if( !is.null(t_cal) ){
    itheta0_bounds=t_cal$itheta0_bounds
  }
  if( length(itheta0_bounds[[1]]) > 0 ){
    for( jj in itheta0_bounds[[1]] ){
      xst[jj] = runif(1, min=tlb[jj],max=tlb[jj]+4)
    }   
  }
  if( length(itheta0_bounds[[2]]) > 0 ){
    for( jj in itheta0_bounds[[2]] ){
      xst[jj] = runif(1, min=tub[jj]-4,max=tub[jj])
    }
  }
  if( length(itheta0_bounds[[3]]) > 0 ){
    for( jj in itheta0_bounds[[3]] ){
      xst[jj] = runif(1, min=tlb[jj],max=tub[jj])
    }
  }
  if( !p_cal$opt_B ){
    if( exists("itheta0_bounds",where=p_cal,inherits=FALSE) ){
      xst = p_cal$inv_transform(xst,pc=p_cal)
    }
    if( exists("itransform",where=p_cal,inherits=FALSE) ){
      if( p_cal$itransform ){ xst = p_cal$inv_tau(xst,pc=p_cal) }
    }
  }
  return(xst)
}

lpo_opt = function(xst,bfgs,pc,tc)
{
  maxiter = 5
  ii = 1
  while( ii <= maxiter ){
    if( bfgs ){
      if( pc$opt_B ){
        Catch = pc$tryCatch.W.E(optim(xst, fn=pc$lpost_0,
                gr=pc$glpost_0, pc=pc, method="L-BFGS-B",
                lower=pc$tlb, upper=pc$tub,
                control=list(fnscale = -1,maxit=1000)))
      } else {
        Catch = pc$tryCatch.W.E(optim(xst, fn=pc$lpost_0,
                gr=pc$glpost_0, pc=pc, method="BFGS",
                control=list(fnscale = -1,maxit=1000)))
      }
    } else {
      if( pc$opt_B ){
        Catch = pc$tryCatch.W.E(optim(xst, fn=pc$lpost_0,
                pc=pc, lower=pc$tlb, upper=pc$tub,
                control=list(fnscale = -1,maxit=10000)))
      } else {
        Catch = pc$tryCatch.W.E(optim(xst, fn=pc$lpost_0,
                pc=pc, control=list(fnscale = -1,maxit=10000)))
      }
    }
    if( is(Catch$value,"list") ){
      return(Catch)
    } else {
      xst = pc$calc_xst(pc,tc)
      while( is.infinite(pc$lpost_0(xst, pc=pc)) ){
        xst = pc$calc_xst(pc,tc)
      }
      ii = ii+1
      if( ii > maxiter ){ return(Catch) } else { next }
    }
  }
}

nuts_imp = function(xi,p_cal)
{
  # Use the fused single-callback log-posterior value+gradient evaluator when
  # available (attached to p_cal as lpg_0); otherwise fall back to the separate
  # value/gradient callbacks. Bitwise-identical draws either way.
  # Mass-matrix type is read from p_cal$nuts_metric (set by the caller);
  # default to "dense" if unset.
  nmetric = if( is.null(p_cal$nuts_metric) ) "dense" else p_cal$nuts_metric
  # NUTS is reached via p_cal$NUTS (attached by the caller): nuts_imp is defined
  # in the global environment and cannot see the NUTS sourced local=TRUE into
  # the calc_bayes_0 frame, so a bare NUTS(...) call would fail in the parallel
  # workers ("could not find function NUTS").
  if( !is.null(p_cal$lpg_0) ){
    lpg = function(x) p_cal$lpg_0(x, p_cal)
    p_cal$NUTS(xi,fg=lpg,n_iter=p_cal$niter,
         warmup=p_cal$warmup,metric=nmetric,diagnostics=TRUE,verbose=FALSE)
  } else {
    p_cal$NUTS(xi,f=p_cal$lpost_0,grad_f=p_cal$glpost_0,n_iter=p_cal$niter,
         warmup=p_cal$warmup,metric=nmetric,diagnostics=TRUE,verbose=FALSE)
  }
}
