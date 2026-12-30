#!/usr/bin/env python3
"""R40 rigorously rational closed-form Maxwell angular-tail certificate.
All inequalities that are labeled rigorous use fractions, factorials, and
certified Machin-series rational enclosures of pi. Any floating diagnostics
are explicitly non-certifying comparisons.
"""
import json
import math
from fractions import Fraction as F
from pathlib import Path
from decimal import Decimal, localcontext
import mpmath as mp
from scipy.special import jv
import numpy as np
ROOT=Path(__file__).resolve().parent

def atan_interval(x, terms=30):
    S=F(0)
    for k in range(terms):
        S += (-1)**k*x**(2*k+1)/F(2*k+1)
    nextterm=(-1)**terms*x**(2*terms+1)/F(2*terms+1)
    return (min(S,S+nextterm),max(S,S+nextterm))

al,au=atan_interval(F(1,5)); bl,bu=atan_interval(F(1,239))
pi_lo_exact=16*al-4*bu
pi_up_exact=16*au-4*bl
pi_lo=F(314159265358979,100000000000000)
pi_hi=F(314159265358980,100000000000000)
assert pi_lo<pi_lo_exact<pi_up_exact<pi_hi
c=299792458
xlo=F(450000000,c)*pi_lo
xhi=F(450000000,c)*pi_hi
klo=F(60000000000,c)*pi_lo
khi=F(60000000000,c)*pi_hi
# C_D=pi/19200; Kd=(k^2+200 k+20000)/768, Kinf=k^2/76800
kdlo=(klo*klo+200*klo+20000)/768
kdhi=(khi*khi+200*khi+20000)/768
kfinfhi=khi*khi/76800

def B_hi(n):
    # Bound: for n >= 12 and 0<=xt<=4.716, |J_n(xt)|<= (xt/2)^n/n!
    return F(2,n+2)*(xhi/2)**(2*n)/F(math.factorial(n)**2)

def weighted_tail_hi_sq(M):
    geometric=(xhi/F(2*(M+3)))**2
    assert geometric<1
    return B_hi(M)+B_hi(M+1)+2*B_hi(M+2)/(1-geometric)

def weighted_component_lower_sq(n):
    # Alternating Bessel expansion: J_n(z) >= z^n/(2^n n!) [1-z^2/(4(n+1))].
    # The bracketed expression below is integral_0^1 4 t^(2n+3) (1 - A t^2)^2 dt.
    A_hi=xhi*xhi/F(4*(n+1))
    coeff_lo=(xlo/2)**n/F(math.factorial(n))
    term=F(1,2*n+4)-2*A_hi/F(2*n+6)+A_hi*A_hi/F(2*n+8)
    # expression decreases as A increases on actual interval
    assert A_hi<1
    return 4*coeff_lo*coeff_lo*term

M=13
U13=weighted_tail_hi_sq(M)
T13_up=F(4138158,10**12)  # 4.138158e-6 V/m per E0=1 V/m
assert U13<T13_up*T13_up
residual=F(1,100000)
assert (kdhi*(T13_up+residual))<F(1,100)
assert (kfinfhi*(T13_up+residual))<F(1,1000)
# Certify for M=12: even the exact weighted incident tail alone does not meet the 0.01 passivity-bound target.
L12=weighted_component_lower_sq(12)+weighted_component_lower_sq(13)
T12_lo=F(1424,10**8) # 1.424e-5
assert L12>T12_lo*T12_lo
assert kdlo*T12_lo>F(1,100)
# Prove lower-M cannot pass the same nonnegative tail-based bound: nested Fourier tails W_M pointwise.
# Self check existing R39 numbers
mp.mp.dps=65
x=mp.mpf('450000000')*mp.pi/mp.mpf(str(c))
k0=mp.mpf('60000000000')*mp.pi/mp.mpf(str(c))
Kd=(k0*k0+200*k0+20000)/768

def wt_direct(M):
    f=lambda t:4*t**3*(mp.besselj(M,x*t)**2+mp.besselj(M+1,x*t)**2+2*sum([mp.besselj(n,x*t)**2 for n in range(M+2,M+20)]))
    return mp.sqrt(mp.quad(f,[0,1]))
# high precision diagnostic; not relied on for proof
wt13=wt_direct(13);wt12=wt_direct(12)
R=Path(__file__).resolve().parent
result={
 'date_kst':'2026-11-01',
 'status': 'Rigorous conditional angular-passivity certificate; NOT a computed 27-mode full Maxwell solution',
 'pi_machin': {'series_terms':30,'pi_decimal_bracket':[str(float(pi_lo)),str(float(pi_hi))],
              'exact_enclosure_tests_passed':True},
 'material':{'frequency_Hz':30000000000,'radius_m':0.025,'length_m':0.01,'beta':0.5,'delta':0.03,
             'transverse_incidence_fraction':0.30,'detector_min_distance_m':0.01},
 'weighted_fourier_tail':{'identity':'W_M(r)=J_M(xr/a)^2+J_(M+1)(xr/a)^2+2 sum_(n>=M+2) J_n(xr/a)^2',
 'weighted_norm_squared':'4 int_0^1 t^3 W_M(at) dt',
 'upper_formula':'U_M=B_M+B_(M+1)+2 B_(M+2)/(1-(x/(2(M+3)))^2); B_n=2/(n+2)*((x/2)^n/n!)^2',
 'M13_upper_rational_Vperm': '4138158/1000000000000',
 'M13_actual_diagnostic':mp.nstr(wt13,22),
 'M12_lower_rational_Vperm': '1424/100000000',
 'M12_actual_diagnostic':mp.nstr(wt12,22),
 'M13_upper_inequality_verified_exact_rationals':True,
 'M12_lower_inequality_verified_exact_rationals':True,
 'minimal_M_for_specified_weighted_passivity_certificate_at_eta_1e-5':13,
 'minimum_symmetric_number_modes':27},
 'continuous_residual':{'assumed_max_Linfinity_Vperm':1e-5,'actually_measured':False,
 'M13_farfield_bound_upper_V':float(kfinfhi*(T13_up+residual)),
 'M13_nearfield_bound_upper_Vperm':float(kdhi*(T13_up+residual)),
 'required_targets':{'farfield_V':1e-3,'nearfield_Vperm':1e-2},
 'M12_nearfield_lower_bound_on_CERTIFICATE_Vperm':float(kdlo*T12_lo),
 'gain_farfield_m':float(kfinfhi),'gain_nearfield':float(kdhi)},
 'm0_obstruction':{
  'x_kperp_a':mp.nstr(x,30),'J1_x':mp.nstr(mp.besselj(1,x),30),
  'retained_squared_angular_norm_fraction':mp.nstr(mp.besselj(1,x)**2,30),
  'omitted_squared_angular_norm_fraction':mp.nstr(1-mp.besselj(1,x)**2,30),
  'unavoidable_rms_residual_Vperm_for_m0_candidate':mp.nstr(mp.sqrt(1-mp.besselj(1,x)**2),30),
  'derivation':'Axisymmetric susceptibility and free-space dyadic Green preserve vector Fourier m; m0-only candidate cannot produce any nonzero-m incident source.'}
}
(ROOT/'R40_CERTIFICATE.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
with (ROOT/'R40_PROOF_LOG.txt').open('w') as file:
    for k,v in [ ('pi machIn exact enclosure',True),('x_upper',str(float(xhi))),('K_near_upper',str(float(kdhi))),
                ('M13 weighted exact rational upper',str(float(T13_up))),('M13 residual upper',str(float(residual))),
                ('M13 nearfield combined upper V/m',str(float(kdhi*(T13_up+residual)))),
                ('M13 farfield combined upper V',str(float(kfinfhi*(T13_up+residual)))),
                ('M12 weighted exact rational lower',str(float(T12_lo))),('M12 nearfield CERTIFICATE lower',str(float(kdlo*T12_lo))),
                ('M12 direct diagnostic',mp.nstr(wt12,30)), ('M13 direct diagnostic',mp.nstr(wt13,30))]:
        file.write(f'{k}: {v}\n')
print(json.dumps({k:result[k] for k in ('weighted_fourier_tail','continuous_residual','m0_obstruction')},indent=2))
