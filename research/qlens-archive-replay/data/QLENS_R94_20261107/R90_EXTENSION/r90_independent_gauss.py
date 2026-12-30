#!/usr/bin/env python3
"""Independent noncertifying Gauss diagnostic for R90 frozen test polynomials.

Uses direct scipy PPoly spline evaluation and Gauss-Legendre integration,
not exact moments and not the Green operator. Only crosschecks the Fraction proof.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import json
import numpy as np
from scipy.interpolate import PPoly
from numpy.polynomial import Chebyshev, Polynomial as Poly
from numpy.polynomial.legendre import leggauss
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
cert=json.loads((HERE/'R90_EXACT_DIVERGENCE_FREE_MULTI_CERTIFICATE.json').read_text())
A=.025;L=.01;beta=.5;delta=.03;k=2*np.pi*30e9/299792458;k2=k*k
frozen=np.load(ROOT/'R87_EXTENSION/R87_FROZEN_CARDINAL_DYADICS.npz')
rpp=PPoly(frozen['rcard_c'],frozen['rn'],extrapolate=True)
zpp=PPoly(frozen['zcard_c'],frozen['zn'],extrapolate=True)

def grid(knots,lo,hi,n=30):
   points=np.r_[lo,knots,hi];v,w=leggauss(n)
   return (np.concatenate([(a+b)/2+(b-a)/2*v for a,b in zip(points[:-1],points[1:])]),
           np.concatenate([(b-a)/2*w for a,b in zip(points[:-1],points[1:])]))
r,wr=grid(frozen['rn'],0,A);z,wz=grid(frozen['zn'],-L/2,L/2)
t=r/A;x=t*t;y=2*z/L
Ermat=rpp(r);Ezmat=zpp(z)
wn=2*t[:,None]*(wr[:,None]/A)*(wz[None,:]*2/L)
chi=-beta*x/(1+1j*delta)
xx,wwx=leggauss(56);xx=(xx+1)/2;wwx=wwx/2
yy,wwy=leggauss(56)

def pparts(rec,xx,yy,s):
  P=np.zeros((len(xx),len(yy)),complex)
  Px=np.zeros_like(P);Pxx=np.zeros_like(P);Pxxx=np.zeros_like(P);Py2=np.zeros_like(P);Pxy2=np.zeros_like(P)
  for (p,q),c,d in rec['test_polynomial_terms']:
      R=Poly([1,-3,3,-1])*Chebyshev.basis(p,domain=[0,1]).convert(kind=Poly)
      Z=Poly([1,0,-3,0,3,0,-1])*Chebyshev.basis(q).convert(kind=Poly)
      weight=(c+1j*d)/10000
      def outer(rx,zy):return rx[:,None]*zy[None,:]
      P+=weight*outer(R(xx),Z(yy))
      Px+=weight*outer(R.deriv(1)(xx),Z(yy))
      Pxx+=weight*outer(R.deriv(2)(xx),Z(yy))
      Pxxx+=weight*outer(R.deriv(3)(xx),Z(yy))
      Py2+=weight*outer(R(xx),Z.deriv(2)(yy))
      Pxy2+=weight*outer(R.deriv(1)(xx),Z.deriv(2)(yy))
  H=4/A**2*(xx[:,None]*Pxx+(s+1)*Px)+4/L**2*Py2+k2*P
  Hx=4/A**2*(xx[:,None]*Pxxx+(s+2)*Pxx)+4/L**2*Pxy2+k2*Px
  K=s*H+2*xx[:,None]*Hx
  K1=s*P+2*xx[:,None]*Px
  return P,H,K,K1

output=[]
for rec in cert['certifications']:
   data=np.load(ROOT/'R86_EXTENSION'/rec['file']);s=rec['abs_mode']
   for witness in rec['individual_mode_witnesses']:
       m=witness['m'];idx=m+12
       er=Ermat@data['E_r'][idx].reshape(12,10)@Ezmat.T
       ep=Ermat@data['E_phi'][idx].reshape(12,10)@Ezmat.T
       P,H,K,K1=pparts(rec,x,y,s)
       fac=t[:,None]**(s-1)
       u_r=1j*m*fac*P;u_phi=-fac*K1
       h_r=1j*m*fac*H;h_phi=-fac*K
       N=np.sum(wn*(er*np.conj(h_r)+ep*np.conj(h_phi)+k2*chi[:,None]*(er*np.conj(u_r)+ep*np.conj(u_phi))))
       _,h,kf,_=pparts(rec,xx,yy,s)
       D=np.sum(wwx[:,None]*wwy[None,:]*xx[:,None]**(s-2)*(m*m*np.abs(h)**2+np.abs(kf)**2))
       Nre=float(witness['N_re_interval'][0]);Nim=float(witness['N_im_interval'][0]);Dd=float(witness['D_interval'][0])
       dn=abs(N-complex(Nre,Nim));dd=abs(D-Dd)
       assert dn<2e-7 and dd/max(1,Dd)<2e-10,(dn,dd)
       result={'file':rec['file'],'m':m,'gauss_N':[N.real,N.imag],'certified_N':[Nre,Nim],
         'absolute_complex_difference':dn,'gauss_D':float(D),'certified_D':Dd,'relative_D_difference':dd/Dd,
         'noncertifying_quadrature_ratio':float(abs(N)/np.sqrt(D)),
         'comparison_passed':True,'not_used_in_proof':True}
       output.append(result)
       print(rec['file'],m,'N',N,'D',D,'difference',dn,dd/Dd,flush=True)
(HERE/'R90_INDEPENDENT_GAUSS_DIAGNOSTIC.json').write_text(json.dumps(output,indent=2)+'\n')
print('PASS independent Gauss diagnostics',len(output))
