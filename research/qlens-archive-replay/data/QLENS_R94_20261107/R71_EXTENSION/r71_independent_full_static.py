#!/usr/bin/env python3
"""Independent direct 3D high-order quadrature for full static operator, diagnostics only."""
import json, time, numpy as np
from pathlib import Path
from scipy.interpolate import CubicSpline
from numpy.polynomial.legendre import leggauss
W=Path(__file__).resolve().parent
D=np.load(W/'R70_FROZEN_R67_ALL_MODES.npz'); R0=.1; A=.025;H=.005; k=2*np.pi*30e9/299792458
cr=CubicSpline(D['r_nodes'],np.eye(10),axis=0);cz=CubicSpline(D['z_nodes'],np.eye(8),axis=0)
def quad(n=6,NA=96):
 x,weights=leggauss(n)
 rr=[];rw=[];zz=[];zw=[]
 for lo,hi in zip(np.r_[0,D['r_nodes'],A][:-1],np.r_[0,D['r_nodes'],A][1:]):
  rr.extend(((lo+hi)/2+(hi-lo)*x/2).tolist());rw.extend(((hi-lo)*weights/2).tolist())
 for lo,hi in zip(np.r_[-H,D['z_nodes'],H][:-1],np.r_[-H,D['z_nodes'],H][1:]):
  zz.extend(((lo+hi)/2+(hi-lo)*x/2).tolist());zw.extend(((hi-lo)*weights/2).tolist())
 r,z=np.meshgrid(rr,zz,indexing='ij');r=r.ravel();z=z.ravel()
 ww=(np.multiply.outer(rw,zw).ravel()*r)
 bb=(cr(r)[:,:,None]*cz(z)[:,None,:]).reshape(-1,80)
 er=bb@D['E_r'].T;ep=bb@D['E_phi'].T;ez=bb@D['E_z'].T
 phi=2*np.pi*(np.arange(NA)+.5)/NA
 ex=np.exp(1j*np.arange(14)[:,None]*phi); en=np.exp(-1j*np.arange(1,14)[:,None]*phi)
 pr=er@ex-er[:,1:]@en;pp=ep@ex+ep[:,1:]@en;pz=ez@ex-ez[:,1:]@en
 c=np.cos(phi);s=np.sin(phi);chi=-(.5/(1+.03j))*(r/A)**2
 px=chi[:,None]*(pr*c-pp*s);py=chi[:,None]*(pr*s+pp*c);pz=chi[:,None]*pz
 dx=R0-r[:,None]*c;dy=-r[:,None]*s;dz=-z[:,None]+0*c
 rr=np.sqrt(dx*dx+dy*dy+dz*dz)
 proj=dx*px+dy*py+dz*pz
 v=np.array([px,py,pz]); vec=np.array([dx,dy,dz])
 fields=k*k*v/rr[None,:,:]+3*vec*proj[None,:,:]/rr[None,:,:]**5-v/rr[None,:,:]**3
 calc=(fields*ww[None,:,None]).sum(axis=(1,2))/(2*NA)
 return calc
if __name__=='__main__':
 cert=json.loads((W/'R71_FULL_STATIC_27MODE_FINITE_T_CERTIFICATE.json').read_text())
 outputs=[]
 for n in (4,6,8):
  t=time.time();field=quad(n)
  target=cert['static_field_component_intervals_V_m']['y']
  centre=target['real_center']+1j*target['imag_center']
  outputs.append({'piecewise_GL_order':n,'field_real':field.real.tolist(),'field_imag':field.imag.tolist(),'y_difference_from_rational_centre':float(abs(field[1]-centre)),'seconds':time.time()-t})
  print('n',n,'y',field[1],'cert',centre,'error',abs(field[1]-centre),flush=True)
 (W/'R71_INDEPENDENT_FULL_STATIC_DIRECT_QUADRATURE.json').write_text(json.dumps(outputs,indent=2)+'\n')
