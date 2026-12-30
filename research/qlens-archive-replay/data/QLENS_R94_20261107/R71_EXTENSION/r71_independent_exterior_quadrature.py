#!/usr/bin/env python3
"""Independent non-rigorous direct 3D quadrature cross-check for R71 certification."""
import numpy as np, json, time
from pathlib import Path
from scipy.interpolate import CubicSpline
from numpy.polynomial.legendre import leggauss
from scipy.special import erf
W=Path(__file__).resolve().parent
D=np.load(W/'R70_FROZEN_R67_ALL_MODES.npz')
A=.025; H=.005; R0=.1; T=1e12
k=2*np.pi*30e9/299792458
rr=D['r_nodes']; zz=D['z_nodes'];
cs_r=CubicSpline(rr,np.eye(10),axis=0); cs_z=CubicSpline(zz,np.eye(8),axis=0)

def quad(n,phiN=96):
 ga,gw=leggauss(n)
 rr_edges=np.r_[0,rr,A];zz_edges=np.r_[-H,zz,H]
 rn=[]; rw=[]; zn=[];zw=[]
 for lo,hi in zip(rr_edges[:-1],rr_edges[1:]):
  rn.extend(((lo+hi)/2+(hi-lo)*ga/2).tolist());rw.extend(((hi-lo)*gw/2).tolist())
 for lo,hi in zip(zz_edges[:-1],zz_edges[1:]):
  zn.extend(((lo+hi)/2+(hi-lo)*ga/2).tolist());zw.extend(((hi-lo)*gw/2).tolist())
 rad,zax=np.meshgrid(rn,zn,indexing='ij'); wr,wz=np.meshgrid(rw,zw,indexing='ij')
 r=rad.ravel();z=zax.ravel(); w=(wr*wz*rad).ravel()
 B=(cs_r(r)[:,:,None]*cs_z(z)[:,None,:]).reshape(-1,80)
 er=B@D['E_r'].T;ep=B@D['E_phi'].T;ez=B@D['E_z'].T
 chi=-.5*(r/A)**2/(1+.03j)
 phi=2*np.pi*(np.arange(phiN)+.5)/phiN
 e=np.exp(1j*np.arange(14)[:,None]*phi)
 neg=np.exp(-1j*np.arange(1,14)[:,None]*phi)
 phase_r=er@e -er[:,1:]@neg
 phase_phi=ep@e+ep[:,1:]@neg
 phase_z=ez@e-ez[:,1:]@neg
 cp=np.cos(phi);sp=np.sin(phi)
 px=chi[:,None]*(phase_r*cp-phase_phi*sp)
 py=chi[:,None]*(phase_r*sp+phase_phi*cp)
 pz=chi[:,None]*phase_z
 R=np.sqrt(R0**2+r[:,None]**2-2*R0*r[:,None]*cp+z[:,None]**2)
 g=erf(T*R)/(4*np.pi*R)
 vals=k*k*(2*np.pi/phiN)*np.array([np.sum(w[:,None]*g*px),np.sum(w[:,None]*g*py),np.sum(w[:,None]*g*pz)])
 return vals

if __name__=='__main__':
 out=[]
 c=json.loads((W/'R71_EXTERIOR_27MODE_FINITE_T_CERTIFICATE.json').read_text())
 for n in [3,5,8,12]:
  tic=time.time();a=quad(n)
  out.append({'degree_per_piece':n,'azimuth_nodes':96,'E_xyz_real':a.real.tolist(),'E_xyz_imag':a.imag.tolist(),'wall_seconds':round(time.time()-tic,2)})
  print('n',n,'y',a[1], 'sec',round(time.time()-tic,2),flush=True)
 target=c['component_enclosures_V_m']['y']['centre']; tv=target[0]+1j*target[1]
 out.append({'comparison':'absolute difference high-order 3D quadrature vs exact-rational multipole centre, diagnostic only','error_V_m':float(abs(a[1]-tv)),'reference_V_m':target})
 (W/'R71_INDEPENDENT_DIRECT_3D_DIAGNOSTIC.json').write_text(json.dumps(out,indent=2)+'\n')
 print('error',out[-1]['error_V_m'])
