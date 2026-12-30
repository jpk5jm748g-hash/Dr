#!/usr/bin/env python3
"""Q-LENS R62 exact-arithmetic continuum norm certificate.

Proves a global |N_t(t)|/t^2 <= 51/50 for the outgoing Maxwell dyadic
via 700 rational interval steps on [1,8] with analytic tails. Then proves
the graded-cylinder weight-aware Schur upper bound, ||B||<591, and
symbolic exact-operator Chebyshev sufficient orders.

IMPORTANT: No numerical self-consistent Maxwell field is computed by this
script; exact integer tests certify inequalities about bounded operators.
"""
from __future__ import annotations
from fractions import Fraction as F
from pathlib import Path
from math import factorial
import json

HERE=Path(__file__).resolve().parent
alpha=F(51,50)**2-1
assert alpha == F(101,2500)

# For t in [1,8] define f(t)=|N_t|^2-(51t^2/50)^2.
# Exact identity:
# f(t) = 2-t^2+2(t^2-1)cos(t)-2t sin(t)-alpha*t^4.
# Lipschitz on [a,b] from f'(t)=2t(cos(t)-1-t sin(t))-4alpha*t^3:
# |f'(t)| <= 2b(2+b)+4alpha*b^3.
N=20
sin_den=[factorial(2*j+1) for j in range(N+1)]
cos_den=[factorial(2*j) for j in range(N+1)]
err_s=lambda x:x**(2*N+2)/factorial(2*N+2)
err_c=lambda x:x**(2*N+1)/factorial(2*N+1)

def sin_cos_Taylor(x):
    # Horner-style exact fractions; Maclaurin with Lagrange remainders.
    x2=x*x
    S=F(0); C=F(0)
    power=F(1)
    for j in range(N+1):
        sign = 1 if j%2==0 else -1
        C+=sign*power/cos_den[j]
        S+=sign*power*x/sin_den[j]
        power*=x2
    return S,C

n_checks=700
max_upper=None
min_margin=None
max_index=None
for j in range(n_checks):
    a=F(1)+F(j,100)
    b=a+F(1,100)
    S,C=sin_cos_Taylor(a)
    upper=2-a*a+2*(a*a-1)*(C+err_c(a))-2*a*(S-err_s(a))-alpha*a**4
    local_slope=2*b*(2+b)+4*alpha*b**3
    full_upper=upper+local_slope*F(1,100)
    assert full_upper<0, f'Failed at interval {a}, {b}, bound={float(full_upper)}'
    if max_upper is None or full_upper>max_upper:
        max_upper=full_upper
        max_index=j
assert max_upper < -F(33,50) # exact headroom on every middle interval
# The global constant cannot be reduced to 1: at t=6 a rational Taylor
# lower enclosure proves |N_t(6)|/6^2 > 507/500 = 1.014.
S6,C6=sin_cos_Taylor(F(6))
T=F(6)
nt_sq_lower=T**4-T**2+2+2*(T*T-1)*(C6-err_c(T))-2*T*(S6+err_s(T))
assert nt_sq_lower > (F(507,500)*T*T)**2
# 0<t<=1: |Nt|/t^2 <=1/2+t/6<=2/3 <51/50, by R61 identity.
assert F(2,3)<F(51,50)
# t>=8: |Nt| <= t^2+1 <=(1+1/64)t^2.
assert 1+F(1,64) < F(51,50)

# Standard exactly stated parameters and rational math from R61.
a=F(1,40); l=F(1,200); L=2*l
beta=F(1,2); delta=F(3,100)
w_max=beta/delta
k_lo=F(628753,1000); k_hi=F(628754,1000)
# Fully independent rational Machin enclosure for pi and physical k.
def atan_partial(x,n):
    return sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
pi_lo=16*atan_partial(F(1,5),12)-4*atan_partial(F(1,239),5)
pi_hi=16*atan_partial(F(1,5),13)-4*atan_partial(F(1,239),4)
assert F('3.141592')<pi_lo<pi_hi<F('3.141593')
frequency=30_000_000_000
c_light=299_792_458
assert k_lo<2*pi_lo*frequency/c_light<2*pi_hi*frequency/c_light<k_hi
R_hi=F(16736,1_000_000)
assert R_hi**3>3*a*a*L/4
sqrt26_hi=F(509902,100000)
assert sqrt26_hi**2>26
x=F(1,5)
asinh_hi=x-x**3/6+F(3,40)*x**5
J_hi=l*l*sqrt26_hi+a*a*asinh_hi-l*l
q_hi=F(619112,1_000_000)
assert q_hi**3>F(3,4)**5
assert q_hi<F(1)

# Weighted potential split, t0=1/4:
# w(y)=wmax * int_0^1 1_{r_y/a > sqrt(t)} dt.
# On [0,1/4], |D_t| <= D and sup_x integral 1/r <=2*pi*J.
# On [1/4,1], rearrange to the equal-volume ball of radius R(1-t)^(1/3).
# Therefore sup_x integral_D w(y)/|x-y|dy <=
# wmax*(pi*J/2 + (6*pi/5)*R^2*(3/4)^(5/3)).
# Dyadic remainder ||K(x-y)||<=51/50*k^2/(4*pi*|x-y|).
# Using weighted Schur test with h(x)=sqrt(w(x)) gives
# ||sqrt(w)Ksqrt(w)|| <= 51/50*k^2*wmax*(J/8+3/10*R^2*q).
scalar_hi=F(667,20)
assert scalar_hi**2>(1/delta)**2+1
dynamic_hi=F(51,50)*k_hi*k_hi*w_max*(J_hi/F(8)+F(3,10)*R_hi*R_hi*q_hi)
B_hi=scalar_hi+w_max+dynamic_hi
M=591
assert B_hi<F(M), f'Operator upper bound {float(B_hi)} not <{M}'

# The positive accretivity of B implies spec(BB*) subset [1,M^2].
# T_n Chebyshev exact operator residual <=2*((M-1)/(M+1))^n.
nu=M-1; de=M+1
eta_idx=3607
assert 2*pow(nu,eta_idx)*100_000 < pow(de,eta_idx)
assert 2*pow(nu,eta_idx-1)*100_000 >= pow(de,eta_idx-1)
far_coeff_hi=k_hi*k_hi*a*a*L*beta/(8*delta)
far_goal=F(485,10_000_000)
far_idx=3625
assert 2*far_coeff_hi*pow(nu,far_idx)<far_goal*pow(de,far_idx)
assert 2*far_coeff_hi*pow(nu,far_idx-1)>=far_goal*pow(de,far_idx-1)

# Strict conservatism: old M=860 -> 5249; new M=591 -> 3607.
assert eta_idx<5249 and far_idx<5275

result={
 'title':'R62: exact rational weight-aware Schur / Maxwell dyadic verifier',
 'date_KST':'2026-11-02',
 'r61_preserved':True,
 'kernel':{
     'global_const':'51/50',
     'N_t_identity':'N_t(t) = exp(i*t)*(t^2+i*t-1)+1',
     'F_identity':'F(t)=2-t^2+2*(t^2-1)*cos(t)-2*t*sin(t)-(101/2500)*t^4',
     't_0_to_1':'R61 integral bound |N_t|/t^2 <= 1/2+t/6<=2/3',
     't_1_to_8':f'{n_checks} exact rational Taylor interval tests with derivative upper bound',
     't_above_8':'|N_t|/t^2 <= 1+1/t^2 <=65/64 <51/50',
     'taylor_order_sin':2*N+1,
     'taylor_order_cos':2*N,
     'grid_step':'1/100',
     'max_interval_upper_float_diagnostic':float(max_upper),
     'max_interval_upper_index':max_index,
     'max_interval_upper_exact_lt':'-33/50',
     'lower_bound_at_t6':'|N_t(6)|/6^2 > 507/500',
     'checks_all_passed':True},
 'weighted_cylinder':{
     'a_m':'0.025','height_m':'0.010','beta':'0.5','delta':'0.03',
     'w':'(beta/delta)*(r/a)^2','wmax':'50/3',
     'r_shell_parameter_cut':'1/4',
     'R_ball_upper':str(R_hi),
     'k_Machin_bracket_verified':True,
     'J_cylinder_upper_float':float(J_hi),
     'fractional_exponent_q_upper':str(q_hi),
     'dynamic_weighted_upper_float_diagnostic':float(dynamic_hi),
     'B_upper_float_diagnostic':float(B_hi),
     'B_strict_upper':M},
 'chebyshev_exact_operator':{
     'eta_target_V_per_m':'1e-5',
     'far_target_V':'4.85e-5',
     'eta_first_scalar_sufficient_degree':eta_idx,
     'far_first_scalar_sufficient_degree':far_idx,
     'eta_upper_float_diagnostic':2*(nu/de)**eta_idx,
     'far_upper_float_diagnostic':2*float(far_coeff_hi)*(nu/de)**far_idx,
     'continuum_operator_applications_executed':0,
     'explicit_self_consistent_continuous_field_numeric_certificate':False},
 'status':{
     'kernel_bound':'CLOSED','weighted_Schur_bound':'CLOSED',
     'degree_bounds_for_exact_operator_expression':'CLOSED',
     'numerically_evaluated_curved_cylinder_self_consistent_Maxwell_field':'NOT CLOSED',
     'certified_continuum_residual_for_executed_field':'NOT CLOSED',
     '780nm_integrated_hardware_and_30fps_photons':'NOT CLOSED'}
}
(HERE/'R62_CERTIFICATE.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({
    'global_kernel_factor':'51/50',
    'interval_tests_passed':n_checks,
    'tightest_interval_upper_float':float(max_upper),
    'weighted_dynamic_operator_lt':float(dynamic_hi),
    'B_operator_lt':float(B_hi),
    'chosen_M':M,
    'eta_degree':eta_idx,
    'far_degree':far_idx,
    'eta_bound_V_per_m':2*(nu/de)**eta_idx,
    'far_error_bound_V':2*float(far_coeff_hi)*(nu/de)**far_idx,
    'computed_self_consistent_continuous_field':False
},indent=2))
