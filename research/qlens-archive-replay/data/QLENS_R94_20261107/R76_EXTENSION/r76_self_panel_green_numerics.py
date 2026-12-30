#!/usr/bin/env python3
"""R76 non-certified diagnostics for the *remainder* and outgoing dynamic
contribution of one original R75 self-panel. Log term is rigorously computed
by r76_exact_polynomial_log_panel.py. Distinct node counts do NOT provide an
interval bound on continuum quadrature error.
"""
import json,time
import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.chebyshev import chebval2d
from scipy.special import ellipkm1,ellipe
from pathlib import Path
import r76_certified_log_moment as old
P=Path(__file__).resolve().parent
coeff=np.load(old.SOURCE)['E_phi']
a=.025;f=30e9;c=299792458;k=2*np.pi*f/c
r0=float(old.r0);z0=float(old.z0);hr=float(old.hr);hz=float(old.hz);ell=float(old.ell)

def field(s,z):
 E=(s/a)*chebval2d(2*(s/a)**2-1,2*z/.01,coeff)
 return -.5*(s/a)**2/(1+.03j)*E

def setup_points(n):
 nodes,weights=leggauss(n);nodes=(nodes+1)/2;weights=weights/2
 us=[];vs=[];ws=[]
 x=nodes[:,None];y=nodes[None,:];w=weights[:,None]*weights[None,:]
 for su in (-1,1):
  for sv in (-1,1):
   for form in (0,1):
    if form==0: u=su*x+np.zeros_like(y);v=sv*x*y
    else:u=su*x*y;v=sv*x+np.zeros_like(y)
    us.append(u.ravel());vs.append(v.ravel());ws.append(np.broadcast_to((w*x)*hr*hz,u.shape).ravel())
 return np.concatenate(us),np.concatenate(vs),np.concatenate(ws)

def calculate(n,nphi):
 start=time.monotonic()
 u,v,w=setup_points(n);s=r0+hr*u;t=z0+hz*v
 r2=(s-r0)**2+(t-z0)**2
 rho=np.sqrt(r2);d=np.sqrt((r0+s)**2+(t-z0)**2)
 m1=r2/(d*d)
 # cos/R exact angular integral, scaled by s
 K=ellipkm1(m1);E=ellipe(1-m1)
 sA=2/r0*(((r0*r0+s*s+(t-z0)**2)/d)*K-d*E)
 H=sA - 2*np.log(ell/rho)
 p=field(s,t)
 regular=(k*k/(4*np.pi))*np.dot(w,H*p)
 # compute dynamic part, with expm1 avoids cancellation.
 angle=2*np.pi*(np.arange(nphi)+.5)/nphi
 cosine=np.cos(angle)
 sinu=np.sin(angle/2)**2
 dynamic_sum=0j
 for off in range(0,len(s),480):
  ss=s[off:off+480,None]; rr=r2[off:off+480,None]
  rad=np.sqrt(rr+4*r0*ss*sinu[None,:])
  angular=np.sum(cosine[None,:]*np.expm1(1j*k*rad)/rad,axis=1)*2*np.pi/nphi
  dynamic_sum+=np.dot(w[off:off+480]*ss[:,0]*p[off:off+480],angular)
 dynamic=(k*k/(4*np.pi))*dynamic_sum
 Vlog=complex(float((old.S_r[0]+old.S_r[1])/2),float((old.S_i[0]+old.S_i[1])/2))
 # caller may replace Vlog with full-weighted polynomial log certificate
 imported=json.loads((P/'R76_EXACT_FULL_POLYNOMIAL_LOG_PANEL.json').read_text())
 re=imported['rigorous_interval_complex_V_m']['Re'];im=imported['rigorous_interval_complex_V_m']['Im']
 logfull=complex((float(re[0])+float(re[1]))/2,(float(im[0])+float(im[1]))/2)
 return {'order':n,'phi':nphi,'regular_static':{'Re':regular.real,'Im':regular.imag},
 'static_full':{'Re':(logfull+regular).real,'Im':(logfull+regular).imag},
 'dynamic':{'Re':dynamic.real,'Im':dynamic.imag},
 'total_outgoing_self_panel':{'Re':(logfull+regular+dynamic).real,'Im':(logfull+regular+dynamic).imag},
 'seconds':round(time.monotonic()-start,2),'certification':'unverified numerical remainder only, singular log part exact separately'}

res=[]
for n,np_phi in ((16,128),(32,192),(48,256),(64,256)):
 d=calculate(n,np_phi);res.append(d)
 print('DIAG',n,np_phi,d,flush=True)
out={'scope':'one fixed R75 TE0 self-panel; exact log singular contribution + non-certified static regular and dynamic quadrature values','records':res,'conclusion':'Only singular logarithmic panel moment in R76_EXACT_FULL_POLYNOMIAL_LOG_PANEL.json is certified; the remaining values are numerical diagnostics, not interval enclosures.'}
(P/'R76_SELF_PANEL_REMAINDER_DIAGNOSTICS.json').write_text(json.dumps(out,indent=2)+'\n')
