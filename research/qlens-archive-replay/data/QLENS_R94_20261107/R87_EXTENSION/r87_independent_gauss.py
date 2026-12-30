#!/usr/bin/env python3
"""Numerical independent cross-check, NOT interval certification."""
from pathlib import Path
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,json,numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial import Polynomial as Poly, Chebyshev
HERE=Path(__file__).resolve().parent; P=HERE.parent
sys.path.insert(0,str(P/'R67_EXTENSION'))
from r67_vector_26_modes import Problem,A,L,K,chi

def grid(knots,lo,hi,n=24):
    pts=np.r_[lo,knots,hi];u,v=leggauss(n);out=[];weight=[]
    for a,b in zip(pts[:-1],pts[1:]):
        out.extend((a+b)/2+(b-a)/2*u)
        weight.extend((b-a)/2*v)
    return np.asarray(out),np.asarray(weight)

def calc(file,p,q):
    pp=Problem(12,10);r,wr=grid(pp.rn,0,A);z,wz=grid(pp.zn,-L/2,L/2)
    d=np.load(P/'R86_EXTENSION'/file);assert int(d['m_orders'][12])==0
    E=pp.rcard(r)@d['E_phi'][12].reshape(12,10)@pp.zcard(z).T
    x=(r/A)**2;y=2*z/L
    T=Chebyshev.basis(p,domain=[0,1]).convert(kind=Poly)
    R=Poly([1,-2,1])*T
    S=Chebyshev.basis(q,domain=[-1,1]).convert(kind=Poly)
    Z=Poly([1,0,-2,0,1])*S*Poly([1,1j])
    F=R(x)[:,None]*Z(y)[None,:]
    H=(4/A**2)*(x*R.deriv(2)(x)+2*R.deriv()(x))[:,None]*Z(y)[None,:]+(4/L**2)*R(x)[:,None]*Z.deriv(2)(y)[None,:]
    k2=K*K
    ell=H+k2*F
    Wn=2*(r[:,None]/A)**2*(wr[:,None]/A)*(wz[None,:]*2/L)
    N=np.sum(Wn*E*(np.conj(ell)+k2*chi(r)[:,None]*np.conj(F)))
    # exact polynomial integrand in x,y; numeric Gaussian reference
    xx,wx=leggauss(32); yy,wy=leggauss(32)
    xx=(xx+1)/2;wx=wx/2
    RR=R(xx)[:,None]*Z(yy)[None,:]
    HH=(4/A**2)*(xx*R.deriv(2)(xx)+2*R.deriv()(xx))[:,None]*Z(yy)[None,:]+(4/L**2)*R(xx)[:,None]*Z.deriv(2)(yy)[None,:]
    D=np.sum(wx[:,None]*wy[None,:]*np.abs(HH+k2*RR)**2)
    return N,D

def main():
    targets=json.loads((HERE/'R87_TWO_ARRAYS_EXACT_CERTIFICATE.json').read_text())['certificates']
    out=[]
    for t in targets:
        p,q=t['test_indices'];N,D=calc(t['file'],p,q)
        refN=complex(float(t['N_re_interval'][0]),float(t['N_im_interval'][0]));refD=float(t['D_interval'][0])
        maxdiff=max(abs(N-refN),abs(D-refD)/max(abs(D),1))
        assert abs(N-refN)<1e-8 and abs(D-refD)<2e-4
        out.append({'file':t['file'],'p':p,'q':q,'quadrature_N': [N.real,N.imag],
                    'quadrature_D':float(D),'difference_N':abs(N-refN),
                    'difference_D':abs(D-refD),'agreement':True,
                    'not_an_interval_certificate':True})
        print(t['file'],'N=',N,'D=',D,'difference=',abs(N-refN),abs(D-refD))
    (HERE/'R87_GAUSS_CROSSCHECK.json').write_text(json.dumps(out,indent=2))

if __name__=='__main__':main()
