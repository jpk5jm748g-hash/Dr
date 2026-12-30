#!/usr/bin/env python3
"""Q-LENS R64 exact-rational modal truncation and Chebyshev thresholds.

No numerical Maxwell convolution or simulation is done by this file.
All inequality tests are Fraction computations with exact integer arithmetic.
Bessel majorant from NIST DLMF 10.14.4 for real arguments.
"""
from fractions import Fraction as F
from math import factorial, sqrt
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
b=F(1887,800) # strict upper bound for k*(3/10)*a/2
rho=F(295,296) # R62 polynomial geometric rate
kup=F(628754,1000)
a=F(1,40); L=F(1,100); beta=F(1,2); delta=F(3,100)
far=kup*kup*a*a*L*beta/(8*delta)


def t(n):
    return b**(2*n)/factorial(n)**2

def theta2(M):
    assert M>=3
    ratio=b*b/(M+3)**2
    assert 0 < ratio < 1
    return 2*t(M)/(M+2) + 2*t(M+1)/(M+3) + 4*t(M+2)/((M+4)*(1-ratio))


def err2(M,n):
    return 4*rho**(2*n)+theta2(M)


def need_min(M, threshold2):
    n=3500
    while err2(M,n)>=threshold2:
        n+=1
        if n>6000: raise AssertionError('test unsuitable for this M')
    assert err2(M,n-1)>=threshold2
    return n


def main():
    targets=[13,15,16]
    for m in targets:
        print('M',m,'theta upper',sqrt(float(theta2(m))))
    assert theta2(13)<F(4160,10**9)**2
    assert theta2(15)<F(1032,10**10)**2
    assert theta2(16)<F(1477,10**11)**2
    assert theta2(15)<F(188,10**9)**2
    assert theta2(12)>F(1,10**5)**2 # mere failure of this conservative bound
    assert far*far*theta2(13) < F(485,10**7)**2
    assert far*far*theta2(15) < F(968,10**9)**2
    e=need_min(13,F(1,10**10))
    f=need_min(13,(F(485,10**7)/far)**2)
    assert e==3635, e
    assert f==3657, f
    n_old=need_min(15,F(1,10**10))
    n_old_far=need_min(15,(F(485,10**7)/far)**2)
    assert n_old==3607 and n_old_far==3625
    report={
        'date_KST':'2026-11-03',
        'statement':'Exact rational Bessel-weighted angular-tail upper bounds for original graded cylinder',
        'source_inequality':'NIST DLMF 10.14.4 (real x): abs(J_n(x)) <= (abs(x)/2)**n/n!',
        'rational_b':str(b),
        'weighted_relative_tail_bound_squared_formula': '2*t_M/(M+2)+2*t_(M+1)/(M+3)+4*t_(M+2)/((M+4)*(1-b*b/(M+3)^2))',
        'upper_bounds':{str(m): {'modes':2*m+1,'theta_upper_float_display':sqrt(float(theta2(m))),'farfield_amplitude_error_upper_display_V':float(far)*sqrt(float(theta2(m)))} for m in targets},
        'modes_27_rigorous_eta_upper_V_m':'< 4.160e-6 (exact modal continuum solution)',
        'modes_31_rigorous_eta_upper_V_m':'< 1.032e-7 (exact modal continuum solution)',
        'chebyshev_m_13_eta_n':e,
        'chebyshev_m_13_farfield_n':f,
        'chebyshev_m_15_eta_n':n_old,
        'chebyshev_m_15_farfield_n':n_old_far,
        'chebyshev_m_13_eta_upper_float_display_V_m':sqrt(float(err2(13,e))),
        'chebyshev_m_13_farfield_upper_float_display_V':float(far)*sqrt(float(err2(13,f))),
        'prior_degree_fails_this_conservative_scalar_test':True,
        'm_12_bound_not_sufficient_but_actual_m12_NOT_disproved':True,
        'maxwell_modal_equations_numerically_solved_by_this_file':False,
        'fraction_comparisons_all_passed':True,
    }
    (ROOT/'R64_EXACT_MODAL_CERTIFICATE.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
