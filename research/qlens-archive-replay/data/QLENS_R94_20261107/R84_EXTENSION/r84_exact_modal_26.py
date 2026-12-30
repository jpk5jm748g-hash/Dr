#!/usr/bin/env python3
"""R84 exact rational proof of 26-mode Maxwell residual closure.

The proof relies on the R57/R62 passive outgoing-operator lemmas and the
R63/R64 cylindrical Fourier identity, all on the unchanged original cylinder.
New Bessel comparisons, the 25-mode obstruction and Chebyshev indices are
proved with Fraction only; floating point diagnostics are presentation only.
"""
from __future__ import annotations
from fractions import Fraction as F
from math import factorial, sqrt
from pathlib import Path
from hashlib import sha256
from decimal import Decimal, localcontext
import json

HERE=Path(__file__).resolve().parent
ROOT=(HERE.parent if (HERE.parent/'R64_EXTENSION').is_dir() else Path('/mnt/data/qlens_r83_work/QLENS_R83_20261106'))
bhi=F(1887,800)
blo=F(2357,1000)
B2=bhi*bhi
M=F(590054,1000)
q=(M-1)/(M+1)
eps=F(13,10**6)
assert q==F(294527,295527)

def atan_interval(t: F, N: int):
    sm=sum(((-1)**i)*t**(2*i+1)/(2*i+1) for i in range(N))
    tail=((-1)**N)*t**(2*N+1)/(2*N+1)
    return (min(sm,sm+tail), max(sm,sm+tail))

def pi_interval():
    # Machin: pi=16*atan(1/5)-4*atan(1/239), alternating series
    l1,u1=atan_interval(F(1,5),20)
    l2,u2=atan_interval(F(1,239),12)
    return (16*l1-4*u2, 16*u1-4*l2)

def J_sq_upper_integrated(n):
    """Certified upper 2int_0^1 x J_n(2bphys sqrt(x))^2 dx.
    Alternating Bessel terms: 0 < J_n(2t) < t^n/n!*(1-u+v),
    u=t^2/(n+1), v=t^4/(2(n+1)(n+2)), t<=bhi sqrt(x).
    Show t^n(1-u+v) monotone via n - (n+2)bhi^2/(n+1)>0.
    """
    assert n>=12
    assert n-F(n+2,n+1)*B2>0
    c1=B2/(n+1)
    c2=B2**2/(2*(n+1)*(n+2))
    pp=[F(1),-2*c1,c1*c1+2*c2,-2*c1*c2,c2*c2]
    integ=sum(a/(n+2+i) for i,a in enumerate(pp))
    assert integ>0
    return 2*B2**n/F(factorial(n)**2)*integ

def J_sq_poisson_integrated(n):
    return 2*B2**n/F(factorial(n)**2*(n+2))

def decimal(q: F, digs=22):
    with localcontext() as dc:
        dc.prec=digs+16
        return format(Decimal(q.numerator)/Decimal(q.denominator),f'.{digs}g')

def minimal_poly_degree(theta_squared):
    n=1
    while theta_squared+4*q**(2*n)>=eps*eps:
        n+=1
    assert theta_squared+4*q**(2*(n-1))>=eps*eps
    return n

def main():
    pil,piu=pi_interval()
    assert pil>F(31415,10000) and piu<F(22,7)
    # kappa(a)/2 = (3/10)*k*a/2 = pi*(225000000)/299792458.
    bphys_l=pil*F(225_000_000,299_792_458)
    bphys_u=piu*F(225_000_000,299_792_458)
    assert blo<bphys_l and bphys_u<bhi
    assert B2/F(13)<1
    u12=J_sq_upper_integrated(12)
    u13=J_sq_upper_integrated(13)
    tail14=J_sq_poisson_integrated(14)/(1-B2/F(225))
    # R64: theta_M^2 = int_w(J_M^2+J_{M+1}^2+2sum_{n>=M+2} J_n^2).
    theta27=u13+2*tail14
    # Asymmetric S_26={-12,...,+12,+13}, one unretained 13th mode.
    # One omitted |m|=13 mode is exactly half the two-sided |m|=13 energy.
    theta26=u12/F(2)+u13+2*tail14
    # Lower for symmetric |-12...+12|: omitted vector angular tail includes J12^2.
    # J12(2t) >=t^12/12!*(1-t^2/13), and blo*sqrt(x)<=t<=bhi*sqrt(x).
    c1=B2/F(13)
    lower25=2*blo**24/F(factorial(12)**2)*(F(1,14)-2*c1/F(15)+c1*c1/F(16))
    assert lower25>eps*eps
    assert lower25>F(13944,10**9)**2 # 1.3944e-5
    assert theta26<eps*eps
    assert theta26<F(11570,10**9)**2 # 1.1570e-5
    assert theta27<F(3,10**6)**2
    assert theta27<theta26<eps*eps<lower25
    n26=minimal_poly_degree(theta26)
    n27=minimal_poly_degree(theta27)
    assert (n26,n27)==(3756,3532)
    assert theta26+4*q**(2*n26) < F(12995,10**9)**2 #1.2995e-5
    assert theta27+4*q**(2*n27) < F(12991,10**9)**2 #1.2991e-5
    refs=['R57_EXTENSION/R57_PASSIVE_WEIGHTED_MAXWELL_CERTIFICATE_EN.tex',
          'R62_EXTENSION/r62_weighted_sharp_certificate.py',
          'R64_EXTENSION/R64_CURVED_CYLINDER_MODAL_AND_TE0_EN.tex',
          'R80_EXTENSION/QLENS_R80_EXACT_CONTINUUM_UPPER_AND_ARRAY_HANDOFF_EN.tex']
    evidence={p:sha256((ROOT/p).read_bytes()).hexdigest() for p in refs}
    obj={
      'version':'R84', 'date_KST':'2026-11-06',
      'scope':'Original passive outgoing 30GHz graded curved Maxwell cylinder; exact continuous operator B, not a computed field array',
      'incident_polarization':'e_y exp(i*k*((3/10)*X+(sqrt(91)/10)*z))',
      'source_modal_identity':'sum_{|m|>M}|f_m|^2=J_M(kappa)^2+J_{M+1}(kappa)^2+2 sum_{n>=M+2} J_n(kappa)^2',
      'source_plus_minus_symmetry':'each plus/minus m has equal weighted energy under the original plane-wave input',
      'pi_interval_decimal':[decimal(pil),decimal(piu)],
      'b_actual_bounds':[str(blo),str(bhi)],
      'bessel_alternating_upper_formula':'J_n(2t) <= t^n/n!*(1-t^2/(n+1)+t^4/(2*(n+1)*(n+2))), 0<=t<=b, n>=12',
      'bessel_alternating_lower_formula':'J_12(2t) >= t^12/12!*(1-t^2/13)',
      'integrated_J12_squared_upper':decimal(u12),
      'integrated_J13_squared_upper':decimal(u13),
      'integrated_poisson_tail_n_ge_14_upper':decimal(tail14),
      'theta_25_symmetric_squared_lower':decimal(lower25),
      'theta_26_asymmetric_squared_upper':decimal(theta26),
      'theta_27_symmetric_squared_upper':decimal(theta27),
      'theta_25_symmetric_residual_lower_V_m':'>1.3944e-5 for EVERY field with angular support |m|<=12',
      'theta_26_exact_projected_solution_residual_upper_V_m':'<1.1570e-5',
      'theta_27_exact_projected_solution_residual_upper_V_m':'<3.0000e-6',
      '26_mode_set':list(range(-12,14)),
      '27_mode_set':list(range(-13,14)),
      'M_operator_bound':str(M),
      'chebyshev_ratio_exact':str(q),
      '26_mode_finite_exact_operator_polynomial_degree':n26,
      '27_mode_finite_exact_operator_polynomial_degree':n27,
      '26_mode_poly_upper_residual_V_m':'<1.2995e-5',
      '27_mode_poly_upper_residual_V_m':'<1.2991e-5',
      'previous_R80_27_mode_minimal_for_older_bound':3540,
      'polynomial_index_minimality_scope':'minimal for the displayed NEW conservative rational sufficient upper bound, not optimal physical approximation',
      '25_mode_obstruction_scope':'only contiguous symmetric support {-12,...,12}; no assertion that every 25-element arbitrary angular index set must fail',
      'dependency_sha256':evidence,
      'rational_exact_checks_passed':True,
      'executed_26_or_27_mode_numerical_array':False,
      'certified_residual_actual_saved_array':False,
      'NOT_CLOSED':'a fully computed 26/27-mode vector Maxwell numerical field and rigorous continuous residual below target',
    }
    out=HERE/'R84_EXACT_MODAL_CERTIFICATE.json'
    out.write_text(json.dumps(obj,indent=2,ensure_ascii=False)+'\n')
    print('R84 EXHAUSTIVE EXACT RATIONAL MODAL CERTIFICATION: PASS')
    print('b interval',decimal(bphys_l,18),decimal(bphys_u,18),'squeeze',blo,bhi)
    print('25 symmetric lower > 1.3944e-5; estimate',sqrt(float(lower25)))
    print('26 asymmetric upper < 1.1570e-5; estimate',sqrt(float(theta26)))
    print('27 symmetric upper < 3.000e-6; estimate',sqrt(float(theta27)))
    print('26 poly n',n26,'upper approx',sqrt(float(theta26+4*q**(2*n26))))
    print('27 poly n',n27,'upper approx',sqrt(float(theta27+4*q**(2*n27))))
    print('certificate',out)
if __name__=='__main__':main()
