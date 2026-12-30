#!/usr/bin/env python3
"""Exact rational verifier for the R57 real-frequency passive Maxwell iteration bound.

Checks only parameter inequalities and the finite-iteration norm estimate;
DOES NOT numerically carry out N continuum operator applications.
"""
from fractions import Fraction as F
from math import factorial
import json
from pathlib import Path

# Exact decimal/rational inputs. Conservative elementary bounds on pi.
a, L = F(25,1000), F(10,1000)
beta, delta = F(1,2), F(3,100)
c = 299792458
freq = 30_000_000_000
kupper = F(62901,100)
pihi = F(22,7)
assert 2*pihi*freq/c < kupper
volume_upper = pihi*a*a*L
R_upper = F(1674,100000)
assert R_upper**3 > 3*a*a*L/4  # same-volume ball radius
assert volume_upper < F(1965,100_000_000) # 1.965e-5 (conservative)

# ||V_D|| <= 1 + (3/4) k^2 R^2 + k^3 |D|/(12*pi)
# The last term simplifies exactly to k^3 a^2 L / 12.
vupper = 1 + F(3,4)*kupper**2*R_upper**2 + kupper**3*a*a*L/12
assert vupper < F(21385,100)
# ||-i[(1/delta+i)I + sqrt(w) V sqrt(w)]||
# <= (1/delta+1) + (beta/delta) * ||V||
operator_upper = 1/delta + 1 + beta/delta * vupper
M = 3600
assert operator_upper < M

N=300_000_000
x=F(N,2*M*M)
# e^x >= sum_{j=0}^{17} x^j/j! > 100000 exactly.
exp_lower = sum((x**j/F(factorial(j)) for j in range(41)), F(0))
assert exp_lower > 100_000
# Hence q^N <= exp(-x) <= 1/exp_lower < 1e-5.
rigorous_eta_upper=1/exp_lower
assert rigorous_eta_upper < F(1,100000)

# Far-field error in V units <= (k^2 C / 4pi)*eta.
# C=pi a^2 L beta/(2delta), so coefficient = k^2 a^2 L beta/(8delta).
far_coeff_upper=kupper**2*a*a*L*beta/(8*delta)
far_upper=far_coeff_upper * rigorous_eta_upper
assert far_upper < F(1,10000) # <1e-4 V

report = {
    'model':'Q-LENS R56 original 30GHz finite cylinder, beta=0.5, delta=0.03, radius=0.025m, length=0.010m',
    'method':'Loss-weighted complex coercivity and exact full-space outgoing Maxwell Green operator (not a periodic or voxel operator)',
    'physical_parameters': {'radius_m':float(a), 'length_m':float(L), 'beta':float(beta),'delta':float(delta),'freq_Hz':freq},
    'verified_rational_upper_bounds':{
      'k0_m^-1_strict_upper':float(kupper),
      'equal_volume_ball_radius_m_strict_upper':float(R_upper),
      'outgoing_Maxwell_V_L2_operator_norm_strict_upper':float(vupper),
      'passivity_transformed_B_norm_strict_upper':float(operator_upper),
      'chosen_M':M},
    'finite_exact_iteration_guarantee':{
      'N':N,
      'step_tau':f'1/{M*M}',
      'ln_bound_argument_N_over_2M2':float(x),
      'exact_rational_exp_series_order':40,
      'exp_series_lower_bound':float(exp_lower),
      'weighted_eta_upper_V_per_m_from_exact_rational_series':float(rigorous_eta_upper),
      'weighted_eta_goal_V_per_m':1e-5,
      'far_field_absolute_error_V_strict_upper':float(far_upper),
      'is_continuum_field_numerically_computed':False,
      'is_rigorous_finite_step_existence_certificate':True},
    'limitations':'The N-fold full continuum Maxwell iteration is mathematically defined but not executed. The guarantee concerns exact real-frequency passive-medium continuum operations. Numerical quadrature/discretization errors, optical 780nm device, hardware and measurements are not certified.',
    'source':'R56 original epsilon/chi; mathematically established radiated-power positivity and exact static-dynamic Green decomposition.'
}
(R:=Path(__file__).resolve().parent).joinpath('R57_RATIONAL_CERTIFICATE.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
