#!/usr/bin/env python3
"""Independent DOUBLE-PRECISION 3D quadrature check, not interval proof."""
from pathlib import Path
import json,time
import numpy as np
from scipy.special import roots_legendre
from numpy.polynomial.chebyshev import chebval2d
P=Path(__file__).resolve().parent
coeff=np.load(P/'source/QLENS_R75_20261105/R75_EXTENSION/R74_EXTENSION/R74_TE0_14x10_SOLUTION.npz')['E_phi']
a=1/40; L=1/100; f=30e9; c=299792458;k=2*np.pi*f/c
r0=13/1120;z0=-1/2000

def integrate(nr,nz,nphi):
    xr,wr=roots_legendre(nr);xr=(xr+1)/2;wr=wr/2
    xz,wz=roots_legendre(nz);xz=xz*L/2;wz=wz*L/2
    s=a*xr[:,None]+np.zeros((1,nz));t=np.zeros((nr,1))+xz[None,:]
    weight=(wr[:,None]*a)*wz[None,:]
    E=(s/a)*chebval2d(2*(s/a)**2-1,2*t/L,coeff)
    Pol=-.5*(s/a)**2/(1+.03j)*E
    angle=2*np.pi*(np.arange(nphi)+.5)/nphi
    co=np.cos(angle);s2=np.sin(angle/2)**2
    d2=(s-r0)**2+(t-z0)**2
    tot=0j
    for x in range(nr):
      d=np.sqrt(d2[x,:,None]+4*r0*s[x,0]*s2[None,:])
      angular=(2*np.pi/nphi)*np.sum(np.sin(k*d)/d*co[None,:],axis=1)
      tot+=np.dot(weight[x,:]*s[x,:]*Pol[x,:],angular)
    return 1j*k*k/(4*np.pi)*tot

res=[]
for nr,nz,nphi in [(16,12,128),(24,20,256),(32,24,384),(48,36,512)]:
    start=time.monotonic();v=integrate(nr,nz,nphi)
    res.append({'nr':nr,'nz':nz,'nphi':nphi,'Re':float(v.real),'Im':float(v.imag),'time_s':round(time.monotonic()-start,3)})
    print(nr,nz,nphi,v,flush=True)
(P/'R77_GLOBAL_SINE_INDEPENDENT_QUADRATURE.json').write_text(json.dumps({'records':res,'note':'diagnostics only; rigorous result in R77_GLOBAL_SINE_TE0_CERTIFICATE.json'},indent=2)+'\n')
