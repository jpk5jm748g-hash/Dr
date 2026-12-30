#!/usr/bin/env python3
"""Exact rational checks for the lossless-cylinder inverse and perturbation bounds."""
from fractions import Fraction as F
from pathlib import Path
import json, math
O=Path(__file__).resolve().parents[1]/'results'
b=F('0.0000545721575'); a=F('0.0005'); L=F('0.01'); R=F('0.0051'); lam=F('0.000000780')
e=1-b; g=1-3*b; kU=2*F(22,7)/lam; kL=6/lam
assert R*R>a*a+(L/2)**2 and g>0 and e>0
# Theorem 1.1 (Chaumont-Frelet et al.), K=0; normalized mu=1.
# ||W|| <= C ||J||, C^2 <= 2 max(4R^2(1+1/g),g/k^2)/(g e^2).
assert 4*R*R*(1+1/g)>1/kL**2
C2=8*R*R*(1+1/g)/(g*e*e)
# W solves the variable Maxwell problem with J = +/- i k chi f.
scale=10**9
def sup_sqrt(x):
 n=math.isqrt((x*scale*scale).numerator//(x*scale*scale).denominator)+1
 u=F(n,scale);assert u*u>x;return u
inv=1+sup_sqrt(C2*kU*kU*b*b)
assert inv<F(10)
# Uniform bound on V for arbitrary twist incl. q=0. x<=1/2: long numerator <=2+K.
# x>=1/2: trans <=1/x+K/2+1/(1+x), long <= 1+max(1,1/x).
Rcut=F('0.0101'); K=kU*Rcut
V=math.floor(max(F(4,3)*(2+K),K/2+F(8,3),F(3)))+1
# Lossy optical perturbation: A_delta=A_0 - V(chi_delta-chi_0).
# |chi_delta-chi_0| <= beta delta. A_delta inverse via Neumann.
delta=F('0.001'); t=inv*V*b*delta;assert t<1
lossinv=inv/(1-t)
# Nominal and robust RF error budgets via normal-equation contraction, exact rational.
Th=F('0.000011360750'); target=F('0.000013'); M=334;n=2300
eta=F('0.00001156');assert Th*Th+4*F(333,335)**(2*n)<eta*eta
# A posteriori physical E norm via chi/w: weighted norm sqrt(w)|E| relation to Q.
# ||Q|| = (delta/sqrt(1+delta^2)) ||sqrt(w)E|| .
# eta = ||B Q-c0||/sqrt(C), so normalized weighted E error <= sqrt(1+delta^2)/delta eta.
rfdelta=F('0.03'); rf_gain=sup_sqrt(1+rfdelta**2)/rfdelta
out={'source':'Chaumont-Frelet, Moiola, Spence, J. Math. Pures Appl. 179 (2023), 183-218, Theorem 1.1; DOI 10.1016/j.matpur.2023.09.004; extension to sharp cylinder proved in R108', 'scope':'exact rational inequalities; original lossless cylinder, arbitrary L2 volume-equation residual; no spatial discretization acceptance','epsilon_min':str(e),'gamma_lower':str(g),'radius_m':str(R),'maxwell_source_gain_squared':str(C2),'A0_inverse_strict_upper_exact':str(inv),'A0_inverse_strict_upper':float(inv),'all_twist_V_norm_upper':V,'passive_perturbation_product_upper':float(t),'A_delta_inverse_upper':float(lossinv),'RF_normalized_weighted_E_error_gain_upper':float(rf_gain),'RF_nominal_actual_acceptance_still_open':True}
(O/'R108_QUANTITATIVE_BOUNDS.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
