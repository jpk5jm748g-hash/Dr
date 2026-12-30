#!/usr/bin/env python3
"""Interior m=0 azimuthal static finite-T integral, with 2-D Duffy-elliptic adaptive quadrature.
Numerical diagnostic only. T=1e12 is replaced by Coulomb under analytic R70 global tail <= 7.11e-19 V/m.
"""
from pathlib import Path
import numpy as np,json,time
from numpy.polynomial.legendre import leggauss
from scipy.special import ellipk,ellipe
from scipy.interpolate import CubicSpline
W=Path(__file__).resolve().parent
D=np.load(W/'R70_FROZEN_R67_ALL_MODES.npz'); ncard=np.load(W/'R70_FROZEN_R69_CARDINAL_SPLINES.npz')
A=.025;H=.005;K=2*np.pi*30e9/299792458
cr=CubicSpline(D['r_nodes'],np.eye(10),axis=0)
cz=CubicSpline(D['z_nodes'],np.eye(8),axis=0)
yvals=D['E_phi'][0].reshape(10,8)

def run(n,r0=.0125,z0=0.):
 t,w=leggauss(n);t=(t+1)/2;w=w/2
 s=t[:,None]; u=t[None,:];wt=w[:,None]*w[None,:]
 parts=[]
 for rs,dr in [(-1,r0),(1,A-r0)]:
  for zs,dz in [(-1,z0+H),(1,H-z0)]:
   for tri in [0,1]:
    if tri==0:
     radial=dr*s*np.ones_like(u); axial=dz*s*u
    else:
     radial=dr*s*u; axial=dz*s*np.ones_like(u)
    r= r0+rs*radial; z=z0+zs*axial
    r=r.ravel();z=z.ravel()
    B1=cr(r);B2=cz(z)
    field=np.einsum('ni,ij,nj->n',B1,yvals,B2)
    P=-(.5/(1+.03j))*(r/A)**2*field
    aux=r0*r0+r*r+z*z
    b=2*r0*r
    m=2*b/(aux+b)
    m=np.minimum(m,np.nextafter(1.,0.))
    cosint=4*(aux*ellipk(m)-(aux+b)*ellipe(m))/(b*np.sqrt(aux+b))
    integ=(P*r*cosint).reshape(n,n)
    parts.append(np.sum(wt*dr*dz*s*integ))
 return K*K/(4*np.pi)*sum(parts)

if __name__=='__main__':
 out=[]
 for n in (12,20,32,48,72,96,144,192):
  t=time.time();v=run(n)
  out.append({'duffy_GL_order':n,'static_m0_azimuthal_real':float(v.real),'static_m0_azimuthal_imag':float(v.imag),'seconds':round(time.time()-t,2)})
  print(n,v,'sec',round(time.time()-t,2),flush=True)
 (W/'R71_INTERIOR_M0_DUFFY_DIAGNOSTIC.json').write_text(json.dumps({'observer_r_m':.0125,'observer_z_m':0.,'m':0,'field_component':'azimuthal','direct_convergent_Coulomb_diagnostics':out,'T':1e12,'T_Coulomb_difference_bound_V_m':'<7.11e-19 based on R70 P bound, diagnostic integration itself not rigorous'},indent=2)+'\n')
