#!/usr/bin/env python3
"""Independent DOUBLE-PRECISION crosscheck (NOT interval-certified)."""
import json, time
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
from numpy.polynomial.chebyshev import chebval2d
P=Path(__file__).resolve().parent
coeff=np.load(P/'source/QLENS_R75_20261105/R75_EXTENSION/R74_EXTENSION/R74_TE0_14x10_SOLUTION.npz')['E_phi']
a=1/40;L=1/100;r0=13/1120;z0=-1/2000;h=1/1120;b=1/2000;f=30e9;c=299792458;k=2*np.pi*f/c

def get(n,nphi):
  nodes,w=roots_legendre(n);nodes=(nodes+1)/2;w=w/2
  theta=2*np.pi*(np.arange(nphi)+0.5)/nphi
  co=np.cos(theta);sinsq=np.sin(theta/2)**2
  total=0j
  for sx in (-1,1):
    for sy in (-1,1):
      for T in (0,1):
        x=nodes[:,None];y=nodes[None,:];z=np.ones((1,n))
        if T==0:
          u=sx*x*z;v=sy*x*y
        else:
          u=sx*x*y;v=sy*x*z
        wt=(w[:,None]*w[None,:]*x)*h*b
        s=r0+h*u;zz=z0+b*v
        q=chebval2d(2*(s/a)**2-1,2*zz/L,coeff)
        Pol=-.5*(s/a)**3/(1+.03j)*q
        d2=(s-r0)**2+(zz-z0)**2
        d=np.sqrt(d2.ravel()[:,None]+4*r0*s.ravel()[:,None]*sinsq[None,:])
        ang=(2*np.pi/nphi)*np.sum(co[None,:]*np.sin(k*d)/d,axis=1).reshape(s.shape)
        total+=np.sum(wt*s*Pol*ang)
  return 1j*k*k/(4*np.pi)*total
out=[]
for n,phi in [(16,128),(32,256),(48,512),(64,512)]:
  t=time.monotonic()
  z=get(n,phi)
  print(n,phi,z, 'sec',round(time.monotonic()-t,2),flush=True)
  out.append({'n':n,'nphi':phi,'Re':float(z.real),'Im':float(z.imag)})
(P/'R77_SINE_INDEPENDENT_QUADRATURE.json').write_text(json.dumps({'records':out,'certified':False},indent=2))
