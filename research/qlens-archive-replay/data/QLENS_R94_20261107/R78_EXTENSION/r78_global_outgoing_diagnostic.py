#!/usr/bin/env python3
"""Q-LENS R78: executed, NON-RIGOROUS independent 3-D cosine + elliptic static diagnostic.
R77 exact sine certificate remains independent. Source is original frozen R74 14x10 TE0.
"""
import json,math,hashlib,time
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.chebyshev import chebval2d
from scipy.special import ellipk,ellipe,ellipkm1
P=Path(__file__).resolve().parent
source=P/'source/R74_TE0_14x10_SOLUTION.npz'
C=np.load(source)['E_phi']
a=.025;L=.010;f=30e9;c=299792458;k=2*math.pi*f/c
r0=13/1120;z0=-.0005;ell=a
Nr=14;Nz=10
assert abs((6+.5)*a/Nr-r0)<1e-17
assert abs((-L/2+(4+.5)*L/Nz)-z0)<1e-17
Dsin=complex(.07286754526509816179875424782189464196,-.03828352850976875385064733887076864386)
assert hashlib.sha256(source.read_bytes()).hexdigest()=='b9546c225c20108adcdee2ab0ff6243c9fd080630f106735324cdbf6362e7c13'

def field(s,z):
    return (-.5*(s/a)**2/(1+.03j))*(s/a)*chebval2d(2*(s/a)**2-1,2*z/L,C)

def scalar_static(s,t):
    d=t-z0
    rr=(s-r0)**2+d*d
    big=(s+r0)**2+d*d
    D=np.sqrt(big);m1=rr/big
    K=ellipkm1(m1);E=ellipe(1-m1)
    # s*int cos(phi)/R dphi: formula stable outside near r0,s0
    return (2/r0)*((r0*r0+s*s+d*d)/D*K-D*E)

def static_self_regular(n):
    nodes,weights=leggauss(n);nodes=(nodes+1)/2;weights/=2
    xx=nodes[:,None]; yy=nodes[None,:]; ww=weights[:,None]*weights[None,:]
    hr=a/Nr/2;hz=L/Nz/2
    vv=0j
    for signx in (-1,1):
      for signy in (-1,1):
        for mode in (0,1):
          if mode==0:u=signx*xx+np.zeros_like(yy);v=signy*xx*yy
          else:u=signx*xx*yy;v=signy*xx+np.zeros_like(yy)
          s=r0+hr*u;t=z0+hz*v
          rho=np.hypot(s-r0,t-z0)
          H=scalar_static(s,t)-2*np.log(ell/rho)
          vv+=np.sum(ww*xx*hr*hz*field(s,t)*H)
    return k*k/(4*math.pi)*vv

def static_others(n):
    x,w=leggauss(n);total=0j
    for i in range(Nr):
      slo=i*a/Nr;shi=(i+1)*a/Nr
      s=(slo+shi)/2+(shi-slo)*x[:,None]/2
      for j in range(Nz):
       if i==6 and j==4:continue
       tlo=-L/2+j*L/Nz;thi=tlo+L/Nz
       t=(tlo+thi)/2+(thi-tlo)*x[None,:]/2
       F=field(np.broadcast_to(s,(n,n)),np.broadcast_to(t,(n,n)))*scalar_static(s,t)
       total+=((shi-slo)*(thi-tlo)/4)*np.sum((w[:,None]*w[None,:])*F)
    return k*k/(4*math.pi)*total

def cos_dynamic(n,nphi):
    x,w=leggauss(n)
    phi=2*math.pi*(np.arange(nphi)+.5)/nphi
    co=np.cos(phi);angsin=np.sin(phi/2)**2
    dtheta=2*math.pi/nphi
    val=0j
    for i in range(Nr):
      slo=i*a/Nr;shi=(i+1)*a/Nr
      ss=(slo+shi)/2+(shi-slo)*x/2
      for j in range(Nz):
       tlo=-L/2+j*L/Nz;thi=tlo+L/Nz
       tt=(tlo+thi)/2+(thi-tlo)*x/2
       s=np.repeat(ss,n);t=np.tile(tt,n)
       W=(np.repeat(w,n)*np.tile(w,n))*(shi-slo)*(thi-tlo)/4
       d=(s-r0)**2+(t-z0)**2
       R=np.sqrt(d[:,None]+4*r0*s[:,None]*angsin[None,:])
       G=np.divide(-2*np.sin(k*R/2)**2,R, out=np.zeros_like(R),where=R>0)
       az=dtheta*np.sum(G*co[None,:],axis=1)
       val+=np.dot(W*s*field(s,t),az)
    return k*k/(4*math.pi)*val

Lfull=json.loads((P/'source/R76_EXACT_FULL_POLYNOMIAL_LOG_PANEL.json').read_text())
logfull=complex(*(np.mean([float(x) for x in Lfull['rigorous_interval_complex_V_m'][ch]]) for ch in ('Re','Im')))
fullselfcert=json.loads((P/'R78_CERTIFIED_FULL_STATIC_SELF_PANEL.json').read_text())['certified_interval_V_m']
fullself=complex(*(np.mean([float(t) for t in fullselfcert[x]]) for x in ('Re','Im')))
results=[]
for n,nphi,selfn in ((4,128,16),(6,192,24),(8,256,32),(10,384,48),(12,512,64)):
 st=time.monotonic()
 stat_regular=static_self_regular(selfn)
 stat_other=static_others(n)
 co=cos_dynamic(n,nphi)
 sta=fullself+stat_other
 full=sta+co+Dsin
 v={'cell_rule':n,'angle_rule':nphi,'self_duffy':selfn,'static_log_exact':str(logfull),
    'static_regular_self_uncertified_check':str(stat_regular),'difference_self_against_certified':abs(logfull+stat_regular-fullself),'static_self_full_certified':str(fullself),'static_other':str(stat_other), 'static_total':str(sta),
    'dynamic_cosine':str(co),'dynamic_sine_certified_R77':str(Dsin),'outgoing_total_diagnostic':str(full),
    'runtime_seconds':round(time.monotonic()-st,2)}
 results.append(v);print(json.dumps(v,indent=1),flush=True)
(P/'R78_GLOBAL_OUTGOING_DIAGNOSTICS.json').write_text(json.dumps({'status':'DIAGNOSTIC ONLY, not an interval proof; exact R77 sine is independent','source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'results':results},indent=2)+'\n')
