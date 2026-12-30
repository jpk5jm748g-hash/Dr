#!/usr/bin/env python3
"""INDEPENDENT numerical cross-check only (not an interval proof).
Uses scipy Bessel jv, complex exponential, Gauss-Legendre on each true spline
segment instead of the rational Bessel/exponential Taylor-moment verifier.
"""
import os,sys,json
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
import numpy as np
from scipy.special import jv
from scipy.interpolate import CubicSpline
from numpy.polynomial.legendre import leggauss
ROOT=Path(__file__).resolve().parent
INPUT=ROOT/'inputs' if (ROOT/'inputs').exists() else ROOT.parent
D=np.load(INPUT/'R87_EXTENSION/R87_FROZEN_CARDINAL_DYADICS.npz')
A=1/40; HALF_L=1/200; NR=12; NZ=10
k=2*np.pi*30e9/299792458; b=k*A*0.3; kap=k*HALF_L*np.sqrt(0.91)
rc=CubicSpline(D['rn']/A,np.eye(NR),axis=0)
zc=CubicSpline(D['zn']/HALF_L,np.eye(NZ),axis=0)

def gl_rows(edges,N):
 t,w=leggauss(N)
 lo=np.asarray(edges[:-1]);hi=np.asarray(edges[1:]);x=(lo[:,None]+hi[:,None])/2+(hi-lo)[:,None]*t/2
 v=(hi-lo)[:,None]*w/2
 return x.ravel(),v.ravel()

x,wr=gl_rows(np.r_[0,D['rn']/A,1],24)
y,wz=gl_rows(np.r_[-1,D['zn']/HALF_L,1],24)
Rbasis=rc(x);Zbasis=zc(y)
radial={n:np.sum((wr*x**3*jv(n,b*x))[:,None]*Rbasis,axis=0) for n in range(15)}
axial=np.sum((wz*np.exp(-1j*kap*y))[:,None]*Zbasis,axis=0)
cert=json.loads((INPUT/'R89_CERTIFIED_GLOBAL_CANCELLATION.json' if (INPUT/'R89_CERTIFIED_GLOBAL_CANCELLATION.json').exists() else ROOT/'R89_CERTIFIED_GLOBAL_CANCELLATION.json').read_text())
results=[]
for item in cert['results']:
 fields=np.load(INPUT/'R86_EXTENSION'/item['array'])
 cross=0j
 for idx,m in enumerate(fields['m_orders']):
  aa=radial[abs(m-1)]*((-1)**abs(m-1) if m-1<0 else 1)*(1j)**(m-1)
  bb=radial[abs(m+1)]*((-1)**abs(m+1) if m+1<0 else 1)*(1j)**(m+1)
  rconj=np.conj((aa-bb)/(2j));pconj=np.conj((aa+bb)/2)
  cross += 2*np.sum(fields['E_r'][idx].reshape(NR,NZ)@axial *rconj)
  cross += 2*np.sum(fields['E_phi'][idx].reshape(NR,NZ)@axial *pconj)
 delta=np.abs(cross-complex(*item['cross_decimal']))
 assert delta<5e-12,(item['array'],delta)
 results.append({'array':item['array'],'cross_integral_real_imag':[cross.real,cross.imag],'reference_exact_rational_decimal':item['cross_decimal'],'absolute_difference_diagnostic':float(delta),'independent_quadrature_segments':{'radial':len(np.unique(x)),'axial':len(np.unique(y))},'proof_status':'NUMERICAL CROSSCHECK ONLY'})
 print('independent Gauss:',item['array'],cross,'difference from rational',delta)
(ROOT/'R89_INDEPENDENT_GAUSS_DIAGNOSTIC.json').write_text(json.dumps(results,indent=2)+'\n')
