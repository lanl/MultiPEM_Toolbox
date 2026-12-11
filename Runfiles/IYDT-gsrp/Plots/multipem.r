########################################################################
#                                                                      #
# This file plots 95% confidence intervals for yield based on its      #
# MLE for various analyses, as well as 95% credible intervals for      #
# yield based on posterior samples from various analyses. All interval #
# bounds are computed from each analysis's saved p_cal$est (no         #
# hand-coded values).                                                  #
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

gen_dir <- "../../../Code"
source(paste(gen_dir,"/extract_estimates.r",sep=""))
source(paste(gen_dir,"/results_io.r",sep=""))

# Standard error from the diagonal of an information-matrix inverse; NA where a
# variance is non-finite or negative (ill-conditioned information).
safe_sd <- function(v){
  v <- as.numeric(v); out <- rep(NA_real_, length(v))
  ok <- is.finite(v) & v >= 0; out[ok] <- sqrt(v[ok]); out
}
z <- qnorm(0.975)

# Analyses summarized by this figure (yield is theta0 column 1, log-yield W).
# Edit `dir` to point at each analysis's results; every bound below is computed
# from the saved p_cal$est, so each directory must have been run through the
# second stage (runMPEM_0.r, with MLE and Bayesian components).
ana <- list(
  list(lab="S",        dir="../Seismic/I-SUGAR-hob-0",   pos=1.0, col="red"),
  list(lab="A",        dir="../Acoustic/I-SUGAR-hob-0",  pos=1.5, col="blue"),
  list(lab="S + A",    dir="../2-Phen-sa/I-SUGAR-hob-0", pos=2.0, col="gray50"),
  list(lab="SE",       dir="../Crater/I-SUGAR-0",        pos=3.0, col="violet"),
  list(lab="O",        dir="../Optical/I-SUGAR-hob-0",   pos=3.5, col="green"),
  list(lab="SE + O",   dir="../2-Phen-oc/I-SUGAR-hob-0", pos=4.0, col="gray50"),
  list(lab="MultiPEM", dir="../4-Phen/I-SUGAR-hob-0",    pos=5.0, col="black"))

# Compute 95% yield (kt) CIs for each analysis from its p_cal$est.
for( k in seq_along(ana) ){
  es <- load_results_est(ana[[k]]$dir)
  # MLE yield CI: event MLE +/- z*SE on the log-yield scale, exponentiated to kt.
  # SE from the event asymptotic covariance, preferring the calibration-adjusted
  # II_nev and falling back to the new-event-only II_nev_0.
  mle0 <- est_native(es$mle_0, "theta0")
  acov <- if( !is.null(es$mle_0$uq$II_nev) ){ es$mle_0$uq$II_nev
          } else { es$mle_0$uq$II_nev_0 }
  if( is.null(mle0) || is.null(acov) ){
    ana[[k]]$mle <- c(NA, NA)
  } else {
    se_w <- safe_sd(diag(as.matrix(acov)))[1]
    ana[[k]]$mle <- exp(c(mle0[1] - z*se_w, mle0[1] + z*se_w))/1e6
  }
  # Bayesian yield CI: quantiles of the event posterior yield samples.
  post0 <- est_native(es$post_0, "theta0")
  ana[[k]]$bay <- if( is.null(post0) ){ c(NA, NA)
                  } else { unname(quantile(exp(post0[,1])/1e6, c(0.025,0.975))) }
}

labs <- sapply(ana, `[[`, "lab")
poss <- sapply(ana, `[[`, "pos")
leg_txt <- c("Seismic (S)","Acoustic (A)","Surface Effects (SE)",
             "Optical (O)","Sugar (1.2 kt)")
leg_col <- c("red","blue","violet","green","orange")

# Capped CI bar, horizontal layout (x = phenomenology, y = yield) ...
draw_ci_h <- function(p, lo, hi, col){
  segments(p, lo, p, hi, lwd=4, col=col)
  segments(p-0.1, lo, p+0.1, lo, lwd=4, col=col)
  segments(p-0.1, hi, p+0.1, hi, lwd=4, col=col)
}
# ... and vertical layout (x = yield, y = phenomenology).
draw_ci_v <- function(p, lo, hi, col){
  segments(lo, p, hi, p, lwd=4, col=col)
  segments(lo, p-0.1, lo, p+0.1, lwd=4, col=col)
  segments(hi, p-0.1, hi, p+0.1, lwd=4, col=col)
}

# Plot of CIs based on MLE (axis upper bound from finite CI bounds only, so an
# ill-conditioned analysis with an unbounded SE does not break the limits)
mle_ubs <- sapply(ana, function(a) a$mle[2])
mle_ub <- max(mle_ubs[is.finite(mle_ubs)])
pdf("ci_plot_mle.pdf",height=4,width=8)
plot(0,0,xlim=c(0.5,5.5),ylim=c(0,mle_ub),
     xlab="Phenomenology",ylab="Yield (kt)",
     type="n",axes=F,frame.plot=TRUE)
axis(1,at=poss,labels=labs,las=2,cex.axis=0.75)
axis(2)
for( a in ana ){ draw_ci_h(a$pos, a$mle[1], a$mle[2], a$col) }
abline(h = 1.2,lty=2,lwd=2,col="orange")
legend("topright",leg_txt,col=leg_col,lwd=2,lty=c(1,1,1,1,2),cex=0.5)
graphics.off()

# Plot of CIs based on MLE (transposed)
pdf("ci_plot_mle_v.pdf",height=8,width=4)
plot(0,0,xlim=c(0,mle_ub),ylim=c(0.5,5.5),
     xlab="Yield (kt)",ylab="Phenomenology",
     type="n",axes=F,frame.plot=TRUE)
axis(1)
axis(2,at=poss,labels=labs,las=2,cex.axis=0.75)
for( a in ana ){ draw_ci_v(a$pos, a$mle[1], a$mle[2], a$col) }
abline(v = 1.2,lty=2,lwd=2,col="orange")
legend("topright",leg_txt,col=leg_col,lwd=2,lty=c(1,1,1,1,2),cex=0.5)
graphics.off()

# Plot of CIs based on posterior samples
bay_ubs <- sapply(ana, function(a) a$bay[2])
bay_ub <- max(bay_ubs[is.finite(bay_ubs)])
pdf("ci_plot_bayes.pdf",height=4,width=8)
plot(0,0,xlim=c(0.5,5.5),ylim=c(0,bay_ub),
     xlab="Phenomenology",ylab="Yield (kt)",
     type="n",axes=F,frame.plot=TRUE)
axis(1,at=poss,labels=labs,las=2,cex.axis=0.75)
axis(2)
for( a in ana ){ draw_ci_h(a$pos, a$bay[1], a$bay[2], a$col) }
abline(h = 1.2,lty=2,lwd=2,col="orange")
legend("topright",leg_txt,col=leg_col,lwd=2,lty=c(1,1,1,1,2),cex=0.5)
graphics.off()
