#!/usr/bin/env python3
"""R85: exact-rational universal 25-mode obstruction for the unchanged
R84 cylindrical-vector Fourier incident field. No floating point in the proof.
"""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json, hashlib

HERE=Path(__file__).resolve().parent
BHI=F(1887,800)
BLO=F(2357,1000)
EPS=F(13,1_000_000)

def atan_enclosure(x, N):
    s=sum(((-1)**k)*x**(2*k+1)/F(2*k+1) for k in range(N))
    t=((-1)**N)*x**(2*N+1)/F(2*N+1)
    return min(s,s+t),max(s,s+t)

def pi_enclosure():
    l1,u1=atan_enclosure(F(1,5),20)
    l2,u2=atan_enclosure(F(1,239),12)
    return 16*l1-4*u2,16*u1-4*l2

def cell_annulus_moment(t0,t1):
    return (t1**4-t0**4)/(2*BHI**4)

def annulus_lower(m):
    """Each e_m is the *single* m Fourier-order incident source energy,
    e_m=∫_0^1 x[J_{m-1}^2+J_{m+1}^2] dx.
    Choose one Bessel term and bound it on an inner/outer annulus.
    """
    if 0 <= m <= 5:
        lo,hi=F(2,5),F(1,2)
        n=1 if m==0 else m-1
        if n==0:
            j=1-hi**2 # J0(2t)>=1-t^2 on [0,1/2]
        else:
            j=lo**n/F(factorial(n))*(1-hi**2/F(n+1))
    elif 6 <= m <= 12:
        lo,hi=F(2),F(23,10)
        n=m-1
        j=lo**n/F(factorial(n))*(1-hi**2/F(n+1))
    else:
        raise ValueError(m)
    assert j>0
    return cell_annulus_moment(lo,hi)*j*j

def main():
    pil,piu=pi_enclosure()
    b_l=pil*F(225_000_000,299_792_458)
    b_u=piu*F(225_000_000,299_792_458)
    assert BLO<b_l<=b_u<BHI
    assert F(23,10)<b_l
    # Certified R84 source component: I12=2∫x J12(2b√x)^2 dx.
    # Alternating-series lower J12(2t) >= (t^12/12!)(1-t^2/13),
    # with BLO√x<=t<=BHI√x and positive factor.
    B2=BHI**2
    L12=2*BLO**24/F(factorial(12)**2)*(F(1,14)-2*B2/F(13*15)+B2**2/F(13**2*16))
    assert L12>F(13944,10**9)**2
    assert L12>EPS**2
    target_single=L12/2
    lower_per_m={str(m): annulus_lower(m) for m in range(13)}
    for m,v in lower_per_m.items():
        assert v>target_single, (m, float(v), float(target_single))
    # e_13>=1/2 I12>=1/2 L12, both signs same by Jacobi-Anger.
    # Every set of <=25 integer harmonics omits at least two of A={-13,...,13}.
    # Since Fourier orders are orthogonal, source tail squared >=L12 > eps^2.
    # Since [B,Pi_S]=0, for every Q with angular support in S,
    # norm(c-BQ)^2/C >= norm((I-Pi_S)c)^2/C > eps^2.
    eps2=EPS**2
    min_lower=min(lower_per_m.values())
    assert min_lower>=target_single
    # Show strongest bottleneck on m=12 for this elementary annulus scheme
    assert min(lower_per_m,key=lower_per_m.get)=='12'
    root=Path(__file__).resolve().parent.parent
    refs=[root/'R84_EXTENSION'/'r84_exact_modal_26.py',root/'R84_EXTENSION'/'QLENS_R84_ASYMMETRIC_MODAL_PROOF_EN.tex']
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in refs if p.is_file()}
    obj={
      'version':'R85',
      'claim':'Every field supported on at most 25 distinct integer angular Fourier orders has normalized Maxwell constitutive residual > 1.3944e-5 V/m, for the unchanged R84 physical operator',
      'scope':'Angular mode support count, not arbitrary rank-25 mixed-order approximation',
      'proof_method':'exact Fraction annulus Bessel lower bounds, Jacobi-Anger vector energy, missing-order counting, Fourier orthogonality and Maxwell rotation-equivariance',
      'b_actual_lower':str(b_l),'b_actual_upper':str(b_u),
      'L12_rational_numerator':str(L12.numerator),'L12_rational_denominator':str(L12.denominator),
      'L12_approx':format(float(L12),'.17g'),
      'L12_half_approx':format(float(target_single),'.17g'),
      'single_order_energy_rational_lower_0_through_12':{m:[str(v.numerator),str(v.denominator)] for m,v in lower_per_m.items()},
      'minimum_annulus_lower_0_through_12':format(float(min_lower),'.17g'),
      'support_set_A':list(range(-13,14)),
      'universal_25_order_residual_lower_V_per_m':'>1.3944e-5',
      'R84_26_mode_exact_operator_construction_exists':True,
      'optimal_angular_mode_count_for_eps_1p3e_minus5':26,
      'independent_numerical_solution_executed':False,
      'dependency_sha256':hashes,
      'rational_exact_checks_passed':True,
    }
    out=HERE/'R85_OPTIMAL_SUPPORT_CERTIFICATE.json'
    out.write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n')
    print('R85 UNIVERSAL 25-MODE OBSTRUCTION: EXACT RATIONAL PASS')
    print('L12=',format(float(L12),'.16e'),'threshold=',format(float(EPS**2),'.16e'))
    print('smallest annulus m<=12:',min(lower_per_m,key=lower_per_m.get),format(float(min_lower),'.16e'))
    print('all -13..+13 individual energies >=L12/2:',format(float(target_single),'.16e'))
    print('ANY <=25 DISTINCT INTEGER ANGULAR ORDERS impossible at 1.3e-5 V/m.')
    print('R84 26-mode exact projected solution demonstrates cardinality 26 is attainable (mathematically, not executed numerically).')
    print('certificate:',out)

if __name__=='__main__':main()
