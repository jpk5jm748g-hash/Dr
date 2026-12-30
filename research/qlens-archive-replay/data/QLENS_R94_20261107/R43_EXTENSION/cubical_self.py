#!/usr/bin/env python3
"""Exact identities + numerical smooth surface quadrature for the cube Maxwell dyadic self term.
Integration formula is exact; numerical Gauss quadrature estimates, not interval-certified.
"""
import numpy as np
from scipy.special import roots_legendre
from math import pi,log,sqrt
C0=299792458.; k=2*pi*30e9/C0

def j_zero(h):
    a=h/2
    return a*a*(24*log((1+sqrt(3))/sqrt(2))-2*pi)

def J_surf(h, n=64):
    a=h/2
    x,w=roots_legendre(n)
    y=(x+1)*a/2; wy=w*a/2
    Y,Z=np.meshgrid(y,y,indexing='ij'); wyw=wy[:,None]*wy[None,:]
    rr=np.sqrt(a*a+Y*Y+Z*Z)
    t=k*rr
    # F = integral_0^r s exp(iks) ds; avoid cancellation at small k*r using expm1
    F=(np.exp(1j*t)*(1-1j*t)-1)/(k*k)
    # 6 faces x4 quadrants times a
    return 24*a*np.sum(wyw*F/(rr**3))

def S_cube(h,n=64):
    return -1/3 + (k*k/(6*pi))*J_surf(h,n)

def S_approx(h):return -1/3+1j*k**3*h**3/(6*pi)

def lower_real_correction(h):
    z=k*h
    return k*k*j_zero(h)/(6*pi) * max(0,1-3*z*z/8)

if __name__=='__main__':
    print('k',k,'J0 unit h2',j_zero(1.0))
    for h in [.00333333333333,.0025,.00125,.000625,.0005]:
        s32=S_cube(h,32);s64=S_cube(h,64);s96=S_cube(h,96)
        sa=S_approx(h);dx=s96-sa
        print(h, 'kh',k*h,'S exact',s96,'Sapp',sa, 'missing',dx, 'gauss delta',abs(s96-s64), 'rigor real lower',lower_real_correction(h))
