# Two-window latent-action admissible set: exact projections

Chapter 38, Theorem 38 gives outer intervals for (eps, d_e, X_j) from two noisy
observation pairs and states that joint sharpness is not asserted. `sharp.py`
computes the exact projections of

    A = { (d,eps,X) : d>0, 0<eps<=1, X_j>=0, |Hh_j-(d+X_j)|<=eH, |Qh_j-eps*X_j|<=eQ }

in exact rational arithmetic, for any number of windows, and checks attainment.

On the Table 18 benchmark the eps, d_e and X1 intervals are confirmed sharp; the
X2 interval narrows by 1.7% (the common turnover d_e couples the windows).
