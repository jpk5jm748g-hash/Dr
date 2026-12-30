#!/usr/bin/env python3
"""Execute the exact curved cylinder Maxwell V on ONE first-Born input.

An exterior quadrature demonstration only. It does not evaluate a
self-consistent solution and it is NOT an interval numerical certificate.
"""
from pathlib import Path
import json, numpy as np
from numpy.polynomial.legendre import leggauss
ROOT=Path(__file__).resolve().parent
k=2*np.pi*30e9/299792458
rmax=1/40; halfheight=1/200; delta=.03; beta=.5
d=np.array([.3,0,np.sqrt(.91)])
obs=[np.array([0.,0.,.04]),np.array([.03,0.,.035])]

def evaluate(x,n):
    rr,ar=leggauss(n);zz,az=leggauss(n);tt,at=leggauss(n)
    rad=(rr+1)*rmax/2;w_rad=ar*rmax/2
    zz=zz*halfheight;w_z=az*halfheight
    theta=(tt+1)*np.pi;w_theta=at*np.pi
    R,Phi,Z=np.meshgrid(rad,theta,zz,indexing='ij')
    xx=R*np.cos(Phi);yy=R*np.sin(Phi)
    rho=np.sqrt((x[0]-xx)**2+(x[1]-yy)**2+(x[2]-Z)**2)
    nvec=np.stack(((x[0]-xx)/rho,(x[1]-yy)/rho,(x[2]-Z)/rho),axis=-1)
    chi=-beta*(R/rmax)**2/(1+1j*delta)
    p=chi*np.exp(1j*k*(d[0]*xx+d[2]*Z))
    G=np.exp(1j*k*rho)/(4*np.pi*rho)
    iso=k*k+1j*k/rho-1/rho**2
    anis=-k*k-3j*k/rho+3/rho**2
    # K(R) e_y = G[iso e_y + anis (n dot e_y)n]
    Ky=G[...,None]*(iso[...,None]*np.array([0,1,0])+
                      anis[...,None]*nvec[...,1,None]*nvec)
    # spherical/cylindrical Jacobian R. Gauss weights incl theta 0...2pi
    weights=w_rad[:,None,None]*w_theta[None,:,None]*w_z[None,None,:]*R
    value=np.sum(Ky*p[...,None]*weights[...,None],axis=(0,1,2))
    return value

results=[]
for p in obs:
    rows=[]
    for n in (24,40,64):
        e=evaluate(p,n)
        rows.append({'gauss_n_each_axis':n, 'V_PBorn_real':list(map(float,e.real)),
                     'V_PBorn_imag':list(map(float,e.imag))})
        print('p',list(p),'n',n,'Green Born result',e)
    e64=np.array(rows[-1]['V_PBorn_real'])+1j*np.array(rows[-1]['V_PBorn_imag'])
    e40=np.array(rows[-2]['V_PBorn_real'])+1j*np.array(rows[-2]['V_PBorn_imag'])
    results.append({'observation_m':list(map(float,p)),'iterations':rows,
                    'n40_64_difference_float_diagnostic':float(np.linalg.norm(e64-e40))})
(ROOT/'R63_EXECUTED_BORN_GREEN_DIAGNOSTIC.json').write_text(json.dumps({
  'description':'Numerically executed outgoing continuous-cylinder Green action on first-Born source at 2 exterior points',
  'model':'30 GHz actual curved graded cylinder, free-space outgoing, nonperiodic',
  'strictly_NOT':'self-consistent scattering field or certified quadrature error',
  'results':results},indent=2)+'\n')
