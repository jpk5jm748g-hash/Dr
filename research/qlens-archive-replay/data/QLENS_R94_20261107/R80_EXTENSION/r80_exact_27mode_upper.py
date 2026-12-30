#!/usr/bin/env python3
"""Q-LENS R80: exact rational finite-index continuum Maxwell *upper* certificate.

This verifies an analytic continuous-operator-polynomial trial, not a sampled
Maxwell field. Requires prior R57/R62/R64 operator and modal lemmas; all new
comparisons are exact Fraction rational comparisons (no floating point proofs).
"""
from __future__ import annotations
from fractions import Fraction as F
from math import factorial, sqrt
from pathlib import Path
from hashlib import sha256
import json

b = F(1887,800)
# The certified bound from R62 is < 590.053166 < 590.054.
Mop = F(590054,1000)
q = (Mop-1)/(Mop+1)
eps = F(13,10**6)  # V/m
tupper = F(12986,10**9)  # 1.29860e-5 V/m

def t(j):
    return b**(2*j)/factorial(j)**2

def theta2(m):
    assert m >= 3
    qm = b*b/(m+3)**2
    assert 0 < qm < 1
    return 2*t(m)/(m+2) + 2*t(m+1)/(m+3) + 4*t(m+2)/((m+4)*(1-qm))

def U2(m,n):
    return theta2(m)+4*q**(2*n)

def decimal_fraction(x, sig=22):
    from decimal import Decimal,localcontext
    with localcontext() as c:
        c.prec=sig+12
        return f'{Decimal(x.numerator)/Decimal(x.denominator):.{sig}g}'

def test():
    assert F(590053166,10**6)<Mop<591
    assert q==F(294527,295527)
    assert theta2(12)>eps**2   # 25 modes fail this certificate, not physical impossibility
    assert theta2(13)<eps**2   # 27 modes pass source truncation test
    n=3400
    while U2(13,n)>=eps**2: n+=1
    assert n==3540
    assert U2(13,n)<tupper**2<eps**2
    assert U2(13,n-1)>eps**2
    # Independent bound using R64's originally rounded operator constant M=591:
    qold=F(295,296)
    assert theta2(13)+4*qold**(2*3546)<eps**2
    assert theta2(13)+4*qold**(2*3545)>eps**2
    def modal_n(m):
        j=3400
        while theta2(m)+4*q**(2*j)>=eps**2: j+=1
        return j
    assert modal_n(14)==3525
    assert modal_n(15)==3524
    # Robust a-posteriori handoff: a NEW computed array must be independently
    # certified this close to the specified exact-operator polynomial in L2.
    n_robust=3800
    eta_robust=F(658,10**8)  # 6.58e-6 V/m, strict upper for exact trial
    normalized_L2_budget=F(1,10**8)  # V/m
    assert U2(13,n_robust)<eta_robust**2
    combined=eta_robust+Mop*normalized_L2_budget
    assert combined==F(1248054,10**11)
    assert combined<eps
    # Minimum from same conservative bound when reserving 1e-8 for L2 error.
    min_with_budget=3540
    while U2(13,min_with_budget)>=(eps-Mop*normalized_L2_budget)**2:min_with_budget+=1
    assert min_with_budget==3765
    # Snapshot source digests for R62, R64, R79 proof audits.
    root=Path(__file__).resolve().parent
    deps={}
    for rel in [
        'R62_EXTENSION/r62_weighted_sharp_certificate.py',
        'R64_EXTENSION/r64_exact_modal_certificate.py',
        'R79_EXTENSION/r79_certified_pde_dual.py',
    ]:
        p=root.parent/rel
        deps[rel]=sha256(p.read_bytes()).hexdigest() if p.is_file() else 'not_bundled'
    output={
        'version':'R80',
        'date_KST':'2026-11-06',
        'physical_system':'unchanged R57 graded passive 30 GHz free-space outgoing Maxwell cylinder',
        'mathematical_object':'27-mode EXACT CONTINUUM operator polynomial (symbolic, finite index; not numerically evaluated array)',
        'operator_B_norm_strict_lt':str(Mop),
        'operator_bound_certificate_from_R62_strict_lt':'590.053166',
        'modal_tail_rational_b':str(b),
        'modal_tail_theta2_formula':'2t_M/(M+2)+2t_(M+1)/(M+3)+4t_(M+2)/((M+4)*(1-b^2/(M+3)^2)), t_n=b^(2n)/(n!)^2',
        'chebyshev_ratio':str(q),
        'target_eps_V_m':str(eps),
        'number_angular_modes':27,
        'M_angular':13,
        'minimum_n_for_THIS_conservative_scalar_bound':n,
        'exact_U2_gt_eps2_at_nminus1':U2(13,n-1)>eps**2,
        'exact_U2_lt_eps2_at_n':U2(13,n)<eps**2,
        'exact_U2_lt_1p29860eminus5_squared':U2(13,n)<tupper**2,
        'source_tail_theta2_decimal':decimal_fraction(theta2(13)),
        'operator_polynomial_term_4q2n_decimal':decimal_fraction(4*q**(2*n)),
        'global_residual_bound_squared_decimal':decimal_fraction(U2(13,n)),
        'certified_strict_upper_from_exact_comparison_V_m':'1.29860e-5',
        'sqrt_upper_diagnostic_only_V_m':sqrt(float(U2(13,n))),
        'sqrt_at_nminus1_diagnostic_only_V_m':sqrt(float(U2(13,n-1))),
        'extra_mode_scalar_tests':{'25_modes_tail_below_target': theta2(12)<eps**2,'29_modes_n':modal_n(14),'31_modes_n':modal_n(15)},
        'chebyshev_polynomial_definition':'p_n(lambda) = T_n((M^2+1-2lambda)/(M^2-1))/T_n((M^2+1)/(M^2-1)); q_(n-1)(lambda)=(1-p_n(lambda))/lambda',
        'exact_continuum_field':'P_n = sqrt(w) B* q_(n-1)(B B*) Pi_13 (i sqrt(w) E_inc)',
        'exact_global_residual_bound':'eta_w(P_n)^2 <= theta2(13)+4*((M-1)/(M+1))^(2n) < (1.29860e-5 V/m)^2',
        'not_proven':'no executed Chebyshev continuous-operator applications; no fully numerical 27-mode array; no a posteriori interval-certified residual for an executed array',
        'robust_a_posteriori_bridge':{
          'exact_polynomial_degree':n_robust,
          'proof_eta_exact_lt_V_m':str(eta_robust),
          'required_norm_bound_for_executed_array':'||Q_h-Q_3800||_L2 / sqrt(C) <= 1e-8 V/m (NOT CHECKED)',
          'triangle_operator_norm_bound':'eta(P_h) <= eta(P_3800) + M ||Q_h-Q_3800||/sqrt(C)',
          'conditional_total_eta_upper_lt_V_m':str(combined),
          'minimal_index_for_THIS_combined_scalar_test':min_with_budget,
          'executed_array_satisfies_required_norm_bound':False,
        },
        'source_verifier_sha256':deps,
        'rational_comparisons_pass':True,
    }
    path=root/'R80_EXACT_27MODE_UPPER_CERTIFICATE.json'
    path.write_text(json.dumps(output,ensure_ascii=False,indent=2)+'\n')
    print('R80 exact-rational proof PASS')
    print('n=3540 upper=',output['certified_strict_upper_from_exact_comparison_V_m'],'V/m')
    print('n=3539 conservative error=',output['sqrt_at_nminus1_diagnostic_only_V_m'],'V/m')
    print('output:',path)

if __name__=='__main__':test()
