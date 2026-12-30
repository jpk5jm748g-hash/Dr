#!/usr/bin/env python3
"""R91: independently derived exact-rational adaptive 26-angular-mode
CONTINUUM operator-polynomial array, with physically correct Bessel envelopes.

IMPORTANT: This is not a computed SPATIAL Maxwell field, nor a certified
spatial discretization. Each entry specifies an exact continuous operator
polynomial with individually calculated degree. It can be executed only
with exact applications of the original continuous outgoing operator.
"""
from __future__ import annotations
import json, math, hashlib, csv
from fractions import Fraction as F
from math import factorial
from decimal import Decimal, localcontext
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=(HERE.parent if (HERE.parent/'R84_EXTENSION').is_dir() else HERE.parent/'QLENS_R90_20261106')
M=F(295027,500)
GAMMA=(M-1)/(M+1)
B0=F(2357825649696,10**12)
DB=F(1,10**12)
E=F(13,10**6)
S=tuple(range(-12,14))
L=16
assert len(S)==26

def atan_iv(x, n):
    sm=sum(((-1)**i)*x**(2*i+1)/F(2*i+1) for i in range(n))
    rem=(-1)**n*x**(2*n+1)/F(2*n+1)
    return (min(sm,sm+rem),max(sm,sm+rem))
def pi_iv():
    l1,u1=atan_iv(F(1,5),20)
    l2,u2=atan_iv(F(1,239),12)
    return (16*l1-4*u2,16*u1-4*l2)

def rational_decimal(f,digits=22):
    with localcontext() as ctx:
        ctx.prec=digits+18
        return format(Decimal(f.numerator)/Decimal(f.denominator), f'.{digits}g')

def bessel_energy_sq_upper(n):
    """I_n=2int_0^1 x J_n(2 bphys sqrt(x))^2 dx, rigorous.

    Use exact rational b0 truncated at j=0..L. Since term ratios in the
    omitted tail are <1, its magnitude is at most the first omitted term.
    |J_n'(u)|<=1 from the Bessel Fourier integral, hence pi-to-b0 error
    <=2|b-b0|.  Integral of (P+remainder)^2 yields exact rational upper.
    """
    assert 0<=n<=14
    coeff=[F((-1)**j)*B0**(n+2*j)/F(factorial(j)*factorial(n+j)) for j in range(L+1)]
    pnorm=sum((2*a*b/F(n+j+k+2) for j,a in enumerate(coeff) for k,b in enumerate(coeff)),F(0))
    assert pnorm>=0
    pabs=sum((4*abs(c)/F(n+2*j+4) for j,c in enumerate(coeff)),F(0))
    remainder=B0**(n+2*(L+1))/F(factorial(L+1)*factorial(n+L+1))
    # Alternating-series bound requires all terms beyond first omitted decreasing.
    assert B0*B0 < F((L+2)*(n+L+2))
    jerr=remainder+2*DB
    out=pnorm+2*jerr*pabs+jerr*jerr
    assert out>0
    return out, pnorm, pabs, jerr

def tail_poisson_upper(n=14):
    # Exact certified envelope for sum_{j>=n} I_j, n>=14.
    assert n>=14
    bcap=F(1887,800)
    first=2*bcap**(2*n)/F(factorial(n)**2*(n+2))
    return first/(1-bcap*bcap/F((n+1)**2))

def integer_degree(source_energy, share):
    assert source_energy>0 and share>0
    # Estimate used only to accelerate search; all returned values rechecked
    # by Fraction arithmetic (and preceding integer is shown non-sufficient).
    n=max(1,int(math.log(float(share/(4*source_energy)))/(2*math.log(float(GAMMA)))))
    while 4*source_energy*GAMMA**(2*n)>=share: n+=1
    while n>1 and 4*source_energy*GAMMA**(2*(n-1))<share:n-=1
    assert 4*source_energy*GAMMA**(2*n)<share
    assert n==1 or 4*source_energy*GAMMA**(2*(n-1))>=share
    return n

def main():
    pl,pu=pi_iv()
    # pi exact rational Machin enclosure; the Bessel-series roundoff budget is truly rigorous.
    bl,bu=(F(225_000_000,299_792_458)*q for q in (pl,pu))
    assert B0-DB<bl<bu<B0+DB
    assert B0>0
    en={n:bessel_energy_sq_upper(n) for n in range(15)}
    up={n:en[n][0] for n in range(15)}
    tail=tail_poisson_upper(15)
    # Exact 26-mode support complement: omitted m=-13 and |m|>=14.
    # E_{-13}=(I_12+I_14)/2; sum_{|m|>=14} E_m=I_13+I_14+2sum_{j>=15}I_j.
    # Hence theta26^2 = I_12/2+I_13+(3/2)I_14+2sum_{j>=15}I_j.
    theta=up[12]/2+up[13]+F(3,2)*up[14]+2*tail
    assert 0<theta<E*E
    dplus_e_safe=F(631,10**8)    # 6.31e-6 V/m
    dplus_e_fail=F(632,10**8)    # 6.32e-6 V/m
    assert theta+dplus_e_safe*dplus_e_safe<E*E
    assert theta+dplus_e_fail*dplus_e_fail>E*E
    # Fourier coefficients in rotating cylindrical frame:
    # E_0=I_1, E_m=(I_{|m|-1}+I_{|m|+1})/2 for m!=0.
    Eu={m:(up[1] if m==0 else (up[abs(m)-1]+up[abs(m)+1])/2) for m in S}
    # Leave 1% strict margin even after adding the exact off-support tail.
    budget=F(99,100)*(E*E-theta)
    share=budget/len(S)
    minimal={m:integer_degree(Eu[m],share) for m in S}
    # A fixed 80-step per-mode buffer strengthens the GLOBAL certified bound
    # while retaining a >17% exact-operation-index reduction relative to R84.
    ns={m:minimal[m]+80 for m in S}
    errors={m:4*Eu[m]*GAMMA**(2*ns[m]) for m in S}
    total=theta+sum(errors.values(),F(0))
    assert total<E*E
    assert total<F(1234,10**8)**2  # <1.2340e-5 V/m exact strict comparison
    assert sum(errors.values(),F(0))<budget
    assert all(v<share for v in errors.values())
    assert all(n>0 for n in ns.values())
    # Explicit new construction in the 26-channel direct sum:
    # H=BB*, X=(M^2+1-2H)/(M^2-1), X0=(M^2+1)/(M^2-1)
    # q_{n-1}(H)=[T_n(X0)-T_n(X)]/[H T_n(X0)]
    # Q_m=B* q_{n_m-1}(H) Pi_m c, and P_m=sqrt(w) Q_m.
    # All scalar coefficients X0 and 2/(M^2-1) are exact rationals.
    X0=(M*M+1)/(M*M-1)
    Y=F(2)/(M*M-1)
    # Stable recurrence for divided difference D_n(X)=(T_n(X0)-T_n(X))/(X0-X).
    # D_0=0, D_1=1, D_{j+1}=2X0 D_j+2T_j(X)-D_{j-1}.
    arr=[]
    for m in S:
        arr.append({
            'mode':m,'chebyshev_index':ns[m],
            'source_energy_upper':rational_decimal(Eu[m],18),
            'residual_sq_upper':rational_decimal(errors[m],17),
            'operator_expression':f'B*[(T_{ns[m]}(X0)-T_{ns[m]}(X))/(H*T_{ns[m]}(X0))]Pi_{m}c',
        })
    hashes={}
    for name in ('R84_EXTENSION/r84_exact_modal_26.py', 'R86_EXTENSION/r86_exact_support_handoff.py',
                 'R90_EXTENSION/r90_exact_divfree_multi.py','R57_EXTENSION/R57_PASSIVE_WEIGHTED_MAXWELL_CERTIFICATE_EN.tex',
                 'R62_EXTENSION/r62_weighted_sharp_certificate.py'):
        fp=ROOT/name
        hashes[name]=hashlib.sha256(fp.read_bytes()).hexdigest()
    cert={
      'version':'R91','date_KST':'2026-11-06',
      'scope':'Only a new EXPLICIT EXACT-CONTINUUM 26-mode OPERATOR-POLYNOMIAL INDEX ARRAY; NOT a spatially computed Maxwell E_h or a numerical discretization residual certificate',
      'original_physical_model_unchanged':True,
      '26_angular_orders':list(S),
      'source_bessel_expansion_L':L,
      'b0_rational':str(B0),'b_error_less_than':str(DB),
      'b_interval_from_pi_Machin':{'lower':rational_decimal(bl,30),'upper':rational_decimal(bu,30)},
      'bessel_derivative_bound':'abs(J_n_prime(u))<=1, by Fourier integral; abs(J_n(2*b*sqrt(x))-J_n(2*b0*sqrt(x)))<=2*DB',
      'bessel_integrals_upper':{str(k):rational_decimal(v,27) for k,v in up.items()},
      'all_bessel_integral_upper_exact_fraction':{str(k):[str(v.numerator),str(v.denominator)] for k,v in up.items()},
      'infinite_bessel_tail_ge_15_upper':rational_decimal(tail,27),
      'correct_exact_26mode_tail_formula':'I12/2 + I13 + 3*I14/2 + 2*sum_{n>=15}I_n',
      'tail_theta26_squared_upper':rational_decimal(theta,27),
      'tail_theta26_upper_V_m_approx':math.sqrt(float(theta)),
      'new_26mode_dplusE_sufficient_bound_V_m':str(dplus_e_safe),
      'new_26mode_dplusE_bracket_upper_V_m':str(dplus_e_fail),
      'new_dplusE_6p31e_minus6_rational_sufficient':True,
      'epsilon_V_m':str(E),
      'operator_bound_M':str(M),'gamma':str(GAMMA),
      'X0':str(X0),'Y':str(Y),
      'per_mode_budget_squared':rational_decimal(share,28),
      'per_mode_degree_and_bounds':arr,
      'baseline_equal_allocation_minimum_indices':{str(m):minimal[m] for m in S},
      'per_mode_added_degree_buffer':80,
      'certified_strict_eta_lt_1p234e_minus5_V_m':total<F(1234,10**8)**2,
      'total_polynomial_indices':sum(ns.values()),
      'uniform_R84_polynomial_indices':26*3756,
      'total_residual_squared_upper':rational_decimal(total,27),
      'total_residual_V_m_upper_approx':math.sqrt(float(total)),
      'strict_comparison_to_1p3e_minus5':total<E*E,
      'construction_exact_continuum_operator_polynomial':True,
      'executed_continuum_operator_applications':0,
      'computed_spatial_numerical_array':False,
      'certified_spatial_array_continuum_upper':False,
      'input_dependency_sha256':hashes,
      'proof_replay_fraction_only_for_final_comparisons':True,
    }
    (HERE/'R91_ADAPTIVE_EXACT_OPERATOR_CERTIFICATE.json').write_text(json.dumps(cert,indent=2,ensure_ascii=False)+'\n')
    with (HERE/'R91_26MODE_OPERATOR_INDEX_ARRAY.csv').open('w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow(['mode','degree_index_n_m','source_norm_squared_upper_V2_m2','mode_residual_squared_upper_V2_m2'])
        for item in arr:
            wr.writerow([item['mode'],item['chebyshev_index'],item['source_energy_upper'],item['residual_sq_upper']])
    print('R91 exact rational adaptive continuum modal array: PASS')
    print('b true physical',rational_decimal(bl),rational_decimal(bu),'reference',B0)
    print('theta26 squared upper',rational_decimal(theta),'root',math.sqrt(float(theta)))
    print('model gamma',float(GAMMA),'degrees',[(m,ns[m]) for m in S])
    print('sum degrees',sum(ns.values()),'vs uniform',26*3756)
    print('FULL EXACT OPERATOR FIELD eta upper',math.sqrt(float(total)),'target',float(E))
    print('NOTE this does NOT certify a computed spatial Maxwell grid array')

if __name__=='__main__':main()
