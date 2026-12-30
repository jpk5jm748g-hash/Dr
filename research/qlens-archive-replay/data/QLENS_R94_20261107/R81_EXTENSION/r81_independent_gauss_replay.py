#!/usr/bin/env python3
"""Independent floating-point tensor-Gauss check of R81 R79-PDE dual.
Diagnostic only: R81_CERTIFICATE.json exact-rational script owns the proof.
"""
from pathlib import Path
import json, numpy as np
from numpy.polynomial import chebyshev as ch
from numpy.polynomial.legendre import leggauss
HERE=Path(__file__).resolve().parent
P0=HERE/'R75_TE0_18x12_ORIGINAL.npz'
P1=HERE/'R81_TE0_18x12_DUAL_REPAIRED.npz'
a=1/40;L=1/100; beta=0.5;delta=.03;k=2*np.pi*30e9/299792458
out={}
for num in [48,64,96]:
 xx,wx=leggauss(num); yy,wy=leggauss(num)
 x=(xx+1)/2;wx=wx/2
 X,Y=np.meshgrid(x,yy,indexing='ij')
 W=(1-X)**2*(1-Y**2)**2*ch.chebval(2*X-1,[0,0,0,1])*(1+1j*Y)
 vals={}
 for path in [P0,P1]:
  cc=np.load(path)['E_phi']
  sx=2*X-1
  F=ch.chebval2d(sx,Y,cc)
  Fx=2*ch.chebval2d(sx,Y,ch.chebder(cc,axis=0))
  Fxx=4*ch.chebval2d(sx,Y,ch.chebder(cc,m=2,axis=0))
  Fyy=ch.chebval2d(sx,Y,ch.chebder(cc,m=2,axis=1))
  chi=-beta*X/(1+1j*delta)
  HF=4/a**2*(X*Fxx+2*Fx)+4/L**2*Fyy+k*k*(1+chi)*F
  N=np.sum(wx[:,None]*wy[None,:]*X*np.conj(W)*HF)
  vals[path.stem]={'N_re':float(N.real),'N_im':float(N.imag),'N_abs':float(abs(N))}
 out[str(num)]=vals
print(json.dumps(out,indent=2))
(HERE/'R81_INDEPENDENT_GAUSS_DIAGNOSTIC.json').write_text(json.dumps(out,indent=2)+'\n')
