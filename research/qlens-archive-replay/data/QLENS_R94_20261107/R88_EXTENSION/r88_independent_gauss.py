from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import CubicSpline
W=Path(__file__).resolve().parent
BASE=W if (W/'R87_EXTENSION').is_dir() else W.parent
S=np.load(BASE/'R87_EXTENSION/R87_FROZEN_CARDINAL_DYADICS.npz')
a=0.025;L=0.01
nr,nz=12,10
# Independently construct cardinal interpolation via SciPy from original node arrays;
# 8-point GL exactly integrates polynomial Gram on every piecewise-cubic segment.
rc=CubicSpline(S['rn'],np.eye(nr),axis=0)
zc=CubicSpline(S['zn'],np.eye(nz),axis=0)
x,w=leggauss(8)
def gram_f(spline, knots, lower, upper, weight):
    b=[lower]+list(knots)+[upper]
    ret=np.zeros((len(knots),len(knots)))
    for lo,hi in zip(b[:-1],b[1:]):
        v=(lo+hi)/2+(hi-lo)/2*x
        B=spline(v)
        W=w*(hi-lo)/2*weight(v)
        ret+=B.T@(W[:,None]*B)
    return ret
Gr=gram_f(rc,S['rn'],0,a,lambda v:v**3)
Gz=gram_f(zc,S['zn'],-L/2,L/2,lambda v: np.ones(len(v)))
for fn in ['R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz','R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz']:
 D=np.load(BASE/'R86_EXTENSION'/fn)
 T=0.
 for m in range(26):
  for comp in ('E_r','E_phi','E_z'):
   U=D[comp][m].reshape(nr,nz)
   T+=np.einsum('ij,ik,jl,kl->',U.conj(),Gr,Gz,U,optimize=True).real
 M=4*T/(a**4*L)
 print(fn,'M_independent_GL',repr(M))
