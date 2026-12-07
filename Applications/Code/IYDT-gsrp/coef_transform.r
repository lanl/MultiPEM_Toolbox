########################################################################
#                                                                      #
# Coefficient-transform spec (Option A): the single source of truth    #
# for which forward-model coefficients are notExp-reparametrized.      #
#                                                                      #
# The reparametrization is a property of the forward model, so the     #
# spec is keyed by forward-model function name. `beta` entries apply   #
# to the common-coefficient sub-vector; `betat` entries to the         #
# emplacement-coefficient sub-vector. Each entry gives the 1-based     #
# index within that per-response sub-vector and the sign applied to    #
# notExp, so the native value is  sign * notExp(optimization value).   #
# This matches, element for element, the conversions the forward       #
# models apply internally -- seismic beta[3] = -notExp(.) (f_s), and   #
# optical beta[3]/beta[4] = notExp(.) (f_o) -- and that print_sumstats #
# reports. Forward models still receive OPTIMIZATION-scale values and  #
# apply notExp themselves; this spec drives only native-scale          #
# reporting (print_sumstats) and extraction (extract_estimates).       #
# Forward models with no reparametrization (f_a, f_c) are absent.      #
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

coef_transform_spec <- list(
  f_s = list(betat = list(list(idx = 3L, sign = -1))),
  f_o = list(beta  = list(list(idx = 3L, sign =  1),
                          list(idx = 4L, sign =  1)))
)
