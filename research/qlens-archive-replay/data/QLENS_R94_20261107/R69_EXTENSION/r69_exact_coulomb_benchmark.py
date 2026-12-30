#!/usr/bin/env python3
"""R69 exact-rational outward enclosure for the R67 q=6 interior-Coulomb test.

Inputs: frozen IEEE-754 binary64 r,z,measure nodes from R67 Problem.volume_sources(6).
Mathematical test integrals: J_p = integral_D [(r/a)^p] / |y| d^3 y,
D = {0<=r<=a=1/40, -b<=z<=b, phi in [0,2pi)}, p=0,2.
Numerical rule Q_p = 2*pi*sum_j measure_j*(r_j/a)^p/sqrt(r_j^2+z_j^2).
All returned bounds are exact outward integer rational intervals; no calls to
floating-point sqrt, least squares, or numerical integration during verification.
"""
from __future__ import annotations
import argparse
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json,hashlib
import numpy as np

A=F(1,40); B=F(1,200)
SCALE=10**26

def atan_bracket(inv:int,n:int=27):
    x=F(1,inv)
    terms=sum(((-1)**j)*(x**(2*j+1))/F(2*j+1) for j in range(n))
    e=x**(2*n+1)/F(2*n+1)
    return ((terms,terms+e) if n%2==0 else (terms-e,terms))

def pi_bracket():
    lo1,hi1=atan_bracket(5)
    lo2,hi2=atan_bracket(239)
    return 16*lo1-4*hi2,16*hi1-4*lo2

def sqrt_bracket(n:int,scale:int=10**34):
    m=isqrt(n*scale*scale)
    return F(m,scale),F(m+1,scale)

def asinh_one_fifth_bracket():
    # asinh(1/5) = log[(1+sqrt(26))/5].
    # z=(sqrt(26)-4)/(sqrt(26)+6)>0; log(t) = 2 atanh((t-1)/(t+1)).
    slo,shi=sqrt_bracket(26)
    zlo=(slo-4)/(slo+6); zhi=(shi-4)/(shi+6)
    assert 0<zlo<zhi<F(1,10)
    n=22
    def partial(z):
        return 2*sum(z**(2*j+1)/F(2*j+1) for j in range(n))
    lower=partial(zlo)
    upper=partial(zhi)+2*zhi**(2*n+1)/(F(2*n+1)*(1-zhi*zhi))
    return lower,upper

def exact_integral_brackets():
    plo,phi=pi_bracket()
    hlo,hhi=asinh_one_fifth_bracket()
    s26lo,s26hi=sqrt_bracket(26)
    slo=s26lo/200;shi=s26hi/200
    # J0 = 2*pi*(b*sqrt(a²+b²) + a² asinh(b/a) - b²)
    inside0lo=B*slo+A*A*hlo-B*B
    inside0hi=B*shi+A*A*hhi-B*B
    assert inside0lo>0
    j0=(2*plo*inside0lo, 2*phi*inside0hi)
    # J2 = pi*a²*asinh(b/a) + pi*b/a²*
    #      [(a²+b²)^(3/2)/3 - b²sqrt(a²+b²) + 2b³/3].
    # Elementary interval operations; no monotonicity assumption beyond positivity.
    clo=slo**3/F(3)-B*B*shi+F(2,3)*B**3
    chi=shi**3/F(3)-B*B*slo+F(2,3)*B**3
    assert clo>0
    j2=(plo*(A*A*hlo + B/A**2*clo),
        phi*(A*A*hhi + B/A**2*chi))
    return {0:j0,2:j2}

def floor_sqrt_rational(q:F)->int:
    assert q>=0
    return isqrt(q.numerator//q.denominator)

def floor_ratio_over_sqrt(c:F,d:F)->int:
    # floor(SCALE*c/sqrt(d)), c>=0, d>0, by a single exact integer sqrt.
    assert c>=0 and d>0
    n=SCALE*SCALE*c.numerator*c.numerator*d.denominator
    den=c.denominator*c.denominator*d.numerator
    return isqrt(n//den)

def quadrature_bracket(path:Path):
    z=np.load(path)
    assert set(z.files)=={'r','z','measure'}, z.files
    rv,zv,mv=(z[k] for k in ('r','z','measure'))
    assert rv.shape==zv.shape==mv.shape==(80*6*6,)
    assert rv.dtype==zv.dtype==mv.dtype==np.float64
    totals={0:0,2:0}; n=rv.size
    for rf,zf,mf in zip(rv,zv,mv):
        r=F.from_float(float(rf)); zz=F.from_float(float(zf));meas=F.from_float(float(mf))
        assert F(0)<r<A and -B<zz<B and meas>0
        dist2=r*r+zz*zz
        for p in (0,2):
            c=meas*(r/A)**p
            totals[p]+=floor_ratio_over_sqrt(c,dist2)
    plo,phi=pi_bracket()
    return {p:(2*plo*F(totals[p],SCALE),2*phi*F(totals[p]+n,SCALE)) for p in (0,2)}

def bracket_to_grid(interval,scale=10**24):
    lo,hi=interval
    return [int((lo*scale).numerator//(lo*scale).denominator),
            int(-((-hi*scale).numerator//(-hi*scale).denominator))]

def grid_string(n,scale=10**24):
    if n<0:return '-'+grid_string(-n,scale)
    return str(n//scale)+'.'+str(n%scale).zfill(len(str(scale))-1)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--source',type=Path, default=Path(__file__).parent/'R69_FROZEN_R67_Q6_SOURCES.npz')
    ap.add_argument('--output',type=Path, default=Path(__file__).parent/'R69_EXACT_SINGULAR_BENCHMARK_CERTIFICATE.json')
    args=ap.parse_args()
    J=exact_integral_brackets();Q=quadrature_bracket(args.source)
    out={'scope':'Coulomb singular scalar benchmark at cylinder-axis center ONLY; not the full R67 Maxwell field or its continuum residual',
         'geometry':'a=1/40 m; half-height b=1/200 m; frozen R67 q6 source nodes, all treated as exact dyadic rationals',
         'quadrature_rule':'Q_p = 2*pi*sum_j (binary64-measure_j)*(binary64-r_j/a)^p/sqrt(binary64-r_j^2+binary64-z_j^2)',
         'exact_reference':'J0=2*pi*(b*sqrt(a^2+b^2)+a^2*asinh(b/a)-b^2); J2=pi*a^2*asinh(b/a)+pi*b/a^2*((a^2+b^2)^(3/2)/3-b^2*sqrt(a^2+b^2)+2*b^3/3)',
         'scale':'1e-24', 'source_sha256':hashlib.sha256(args.source.read_bytes()).hexdigest(),
         'term_count':2880,'arithmetic':'integer square-root outward bounds + rational alternating arctan/atanh series',
         'bounds':{}}
    for p in (0,2):
        jlo,jhi=J[p];qlo,qhi=Q[p]
        dlo,dhi=qlo-jhi,qhi-jlo
        assert 0<dlo<dhi
        record={
            'J_integral_integer_bracket_1e-24':bracket_to_grid((jlo,jhi)),
            'Q6_integer_bracket_1e-24':bracket_to_grid((qlo,qhi)),
            'Q_minus_J_integer_bracket_1e-24':bracket_to_grid((dlo,dhi)),
        }
        out['bounds'][f'p{p}']=record
        print(f'p={p} exact J bracket:',*(grid_string(x) for x in record['J_integral_integer_bracket_1e-24']))
        print(f'p={p} Q6 bracket:',*(grid_string(x) for x in record['Q6_integer_bracket_1e-24']))
        print(f'p={p} Q6-J bracket:',*(grid_string(x) for x in record['Q_minus_J_integer_bracket_1e-24']))
    args.output.write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
    print('EXACT_RATIONAL_CERTIFICATE_PASS',args.output)

if __name__=='__main__':main()
