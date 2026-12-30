import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import CubicSpline
from scipy.special import j1
from pathlib import Path
import time
W=Path(__file__).resolve().parent
a=0.025;L=0.01;beta=0.5;delta=0.03;dx=0.3;dz=np.sqrt(0.91);k=2*np.pi*30e9/299792458
C=np.pi*a*a*L*beta/(2*delta)
d=np.load(W/'R70_FROZEN_R67_ALL_MODES.npz');
cr=CubicSpline(d['r_nodes'],np.eye(10),axis=0);cz=CubicSpline(d['z_nodes'],np.eye(8),axis=0)
yvals=d['E_phi'][0].reshape(10,8)

def run(n=10,ntheta=80):
 x,w=leggauss(n);x=(x+1)/2;w=w/2
 rr=np.linspace(0,a,11);zz=np.linspace(-L/2,L/2,9)
 r=np.concatenate([rr[i]+(rr[i+1]-rr[i])*x for i in range(10)])
 z=np.concatenate([zz[i]+(zz[i+1]-zz[i])*x for i in range(8)])
 wr=np.concatenate([(rr[i+1]-rr[i])*w for i in range(10)])
 wz=np.concatenate([(zz[i+1]-zz[i])*w for i in range(8)])
 E=cr(r)@yvals@cz(z).T
 chi=(-beta/(1+1j*delta))*(r/a)**2
 P=chi[:,None]*E
 w2=wr[:,None]*wz[None,:]*r[:,None]
 inc=1j*j1(k*dx*r)[:,None]*np.exp(1j*k*dz*z)[None,:]
 absorption=2*np.pi*np.sum(w2*np.abs(P)**2*(-2*delta)*(a/r[:,None])**2)
 cross=2*np.pi*np.sum(w2*np.conj(P)*inc)
 # for θ modes 0 to π, polar = mu
 mu,wm=leggauss(ntheta)
 f=[]
 for u in mu:
  b=j1(k*r*np.sqrt(1-u*u))
  zzphase=np.exp(-1j*k*z*u)
  f.append(np.sum(w2*P*b[:,None]*zzphase[None,:]))
 f=np.array(f)
 emission=np.pi*k**3/2*np.sum(wm*np.abs(f)**2)
 imresid=absorption-cross.imag-emission
 norm_pw=np.sqrt(2*np.pi*np.sum(w2*np.abs(P)**2/((beta/delta)*(r[:,None]/a)**2)))
 eta_lb=abs(imresid)/(np.sqrt(C)*norm_pw)
 print('n',n,'ntheta',ntheta,'absorption',absorption,'Im Einc',cross.imag,'emission',emission,'Imresid',imresid,'normPw',norm_pw,'eta_lb',eta_lb, 'crossReal',cross.real, flush=True)
 return absorption,cross.imag,emission,imresid,eta_lb
if __name__=='__main__':
 import json
 vals=[]
 for n,th in [(10,60),(16,120),(24,180),(32,240)]:
  absor,c,e,i,eta=run(n,th)
  vals.append(dict(source_GL_order_per_cell=n,polar_angle_order=th,absorption=absor,source_imag=c,radiated_imag=e,dual_imag=i,weighted_global_lower_diagnostic=eta,rigorous=False))
 (W/'R72_INDEPENDENT_SPECTRAL_QUADRATURE.json').write_text(json.dumps({'kind':'independent diagnostic, not used for certification','rows':vals},indent=2)+'\n')

