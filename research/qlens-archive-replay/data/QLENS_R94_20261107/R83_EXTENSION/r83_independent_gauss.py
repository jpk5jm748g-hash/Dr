#!/usr/bin/env python3
"""Independent floating-point crosscheck of R83 exact-fraction moments.
No floating-point result here is a rigorous bound. Polynomial test functions are
constructed with Chebyshev evaluation rather than power-basis Fraction integration.
"""
from pathlib import Path
from hashlib import sha256
import json,numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial import chebyshev as Cheb
HERE=Path(__file__).resolve().parent
xbin=np.load(HERE/'R83_TE0_18x12_15MOMENT_REPAIRED.npz')['E_phi']
raw=json.loads((HERE/'R83_FROZEN_WITNESS_COEFFICIENTS.json').read_text())['coefficients']
k=2*np.pi*30e9/299792458
k2=k*k; A=4/(.025**2); B=4/(.01**2);chi0=-.5/(1+.03j)
records=[]
for n in [36,56,80]:
  xg,wx=leggauss(n); xg=(xg+1)/2; wx=wx/2
  yg,wy=leggauss(n)
  X=xg[:,None];Y=yg[None,:]
  F=np.zeros((n,n),dtype=complex); H=np.zeros_like(F)
  for i in range(18):
    T=np.eye(18)[i]; t=Cheb.chebval(2*xg-1,T);dt=2*Cheb.chebval(2*xg-1,Cheb.chebder(T)); d2t=4*Cheb.chebval(2*xg-1,Cheb.chebder(T,2))
    for j in range(12):
      U=np.eye(12)[j]; u=Cheb.chebval(yg,U);d2u=Cheb.chebval(yg,Cheb.chebder(U,2))
      F+=xbin[i,j]*t[:,None]*u[None,:]
      H+=xbin[i,j]*((A*(xg*d2t+2*dt)+k2*(1+chi0*xg)*t)[:,None]*u[None,:]+B*t[:,None]*d2u[None,:])
  W=np.zeros_like(F);L=np.zeros_like(F)
  for d in raw:
    p,q=d['p'],d['q'];alpha=d['a_int']+1j*d['b_int']
    # R=(1-x)^2 T_p(2x-1); Z=(1-y^2)^2 T_q(y)*(1+iy)
    U=np.eye(p+1)[p];T=Cheb.chebval(2*xg-1,U); Tp=2*Cheb.chebval(2*xg-1,Cheb.chebder(U));Tpp=4*Cheb.chebval(2*xg-1,Cheb.chebder(U,2))
    R=(1-xg)**2*T; Rp=-2*(1-xg)*T+(1-xg)**2*Tp;Rpp=2*T-4*(1-xg)*Tp+(1-xg)**2*Tpp
    V=np.eye(q+1)[q];U=Cheb.chebval(yg,V);Up=Cheb.chebval(yg,Cheb.chebder(V));Upp=Cheb.chebval(yg,Cheb.chebder(V,2))
    z=(1-yg**2)**2*U;zp=-4*yg*(1-yg**2)*U+(1-yg**2)**2*Up;zpp=(-4+12*yg**2)*U-8*yg*(1-yg**2)*Up+(1-yg**2)**2*Upp
    Z=z*(1+1j*yg);Zpp=zpp*(1+1j*yg)+2j*zp
    W+=alpha*R[:,None]*Z[None,:]
    L+=alpha*((A*(xg*Rpp+2*Rp)+k2*R)[:,None]*Z[None,:] + B*R[:,None]*Zpp[None,:])
  ww=wx[:,None]*wy[None,:]
  N=np.sum(ww*X*np.conj(W)*H)
  D=np.sum(ww*abs(L)**2)
  lb=abs(N)/np.sqrt(D)
  records.append({'nodes':n,'N_re':float(N.real),'N_im':float(N.imag),'D':float(D),'lower_estimate':float(lb)})
  print(n,N,D,lb,flush=True)
assert max([abs(a['lower_estimate']-4.156914458612907e-5) for a in records])<1e-12
(HERE/'R83_GAUSS_CROSSCHECK.json').write_text(json.dumps({'type':'independent diagnostic (not proof)','tests':records},indent=2)+'\n')
