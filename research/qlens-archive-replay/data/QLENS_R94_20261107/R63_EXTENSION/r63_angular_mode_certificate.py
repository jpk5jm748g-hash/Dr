#!/usr/bin/env python3
"""R63: exact-rational Jacobi--Anger angular-tail / continuum projection certificate.

The proof uses rational inequalities and the existing R62 exact-continuum
coercivity and Chebyshev bound. Physical Maxwell operator actions are NOT run.
"""
from fractions import Fraction as F
from math import factorial, sqrt
from pathlib import Path
import json, hashlib

ROOT = Path(__file__).resolve().parent
M = 16
b = F(1887,800)    # k<629, a=1/40, d_x=3/10 => (ka d_x)/2 <1887/800
rho = F(295,296)
k_upper = F(628754,1000)
a = F(1,40); L=F(1,100); beta=F(1,2); delta=F(3,100)
far_coeff_upper = k_upper*k_upper*a*a*L*beta/(8*delta)

def theta2(m):
    # |J_n(x)| <= 3*b^n/n! for n>=m>=6, 0<=x<=2b,
    # via e^(b^2/(n+1))<3 and n!-ratio geometric tail.
    assert m>=6 and b*b/(m+1)<1 and b/F(m+1)<1
    return F(18,1)*b**(2*m)/factorial(m)**2 / (1-(b/F(m+1))**2)

def alpha2(n):
    return F(4,1)*rho**(2*n)

# exact rational parameter and tail checks
assert b*b/F(M+1)<1
assert far_coeff_upper < F(515,100)
assert theta2(M) < F(188,10**9)**2  # 1.88e-7
assert theta2(M-1)> F(10,10**7)**2 # conservativeness only

# exact-operator Chebyshev on each selected mode.
eta_goal2 = F(1,10**5)**2
far_goal2 = F(485,10**7)**2  # 4.85e-5
eta_bound2 = theta2(M) + alpha2(3607)
far_bound2 = far_coeff_upper**2 * (theta2(M)+alpha2(3625))
assert eta_bound2 < eta_goal2
assert far_bound2 < far_goal2
# The specific scalar bound with M=15, keeping the same degree, is insufficient.
assert theta2(15)+alpha2(3607) >= eta_goal2
assert far_coeff_upper**2*(theta2(15)+alpha2(3625)) >= far_goal2

# Projection of exact solution Q*: high modes = B^-1 c_high, inverse bound <=1.
# For the implicit 33-mode exact solution Q*^M = B^-1 Π_M c,
# r = c - B Q*^M = (I-Π_M)c, so global η<=sqrt(theta2) exactly.
assert theta2(M) < eta_goal2
assert far_coeff_upper**2*theta2(M) < far_goal2
assert far_coeff_upper**2*theta2(M) < F(968,10**9)**2  # strict 9.68e-7 V bound

# Report float only as diagnostic; the assertions above use Fractions throughout.
report = {
  'title':'R63 33-azimuthal-mode exact continuum Maxwell certificate',
  'KST_date':'2026-11-02',
  'physical_cylinder':'a=1/40 m, height=1/100 m, 30 GHz, chi=-0.5(r/a)^2/(1+0.03i)',
  'incident':'e_y exp(i k [0.3 x + sqrt(0.91) z]) V/m',
  'bessel_mode_cutoff_M':M,
  'retained_azimuthal_modes':2*M+1,
  'bessel_argument_half_upper_exact':str(b),
  'global_tail_weighted_relative_l2_upper':sqrt(float(theta2(M))),
  'global_tail_upper_rational_squared_numerator':str(theta2(M).numerator),
  'global_tail_upper_rational_squared_denominator':str(theta2(M).denominator),
  'exact_33_mode_implicit_solution':{
    'constitutive_residual_upper_V_per_m':sqrt(float(theta2(M))),
    'farfield_error_upper_V':float(far_coeff_upper)*sqrt(float(theta2(M))),
    'numerical_2d_scattering_solve_executed':False
  },
  'finite_exact_operator_polynomial_33_mode':{
    'n_eta':3607,
    'eta_w_upper_V_per_m':sqrt(float(eta_bound2)),
    'n_far':3625,
    'farfield_error_upper_V':sqrt(float(far_bound2)),
    'outgoing_continuum_operator_actions_executed':0
  },
  'R62_previous_operator_norm_upper':591,
  'checks':'all exact rational assertions passed',
  'residual_for_executed_numerical_fullwave_candidate':'NOT CERTIFIED',
  'integrated_device_780nm_cryogenic_and_30fps':'NOT CERTIFIED'
}
(ROOT/'R63_ANGULAR_CERTIFICATE.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
print(json.dumps(report,indent=2,ensure_ascii=False))
