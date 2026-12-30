#!/usr/bin/env python3
"""Actual vector FFT midpoint collocation, NOT a continuum certificate.
Optical carrier-shifted lattice resolves only a selected envelope band."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy import fft
from scipy.sparse.linalg import gmres, LinearOperator
from scipy.ndimage import map_coordinates
from pathlib import Path
import json,time,sys
OUT=Path(__file__).resolve().parents[1]/'results'; OUT.mkdir(exist_ok=True)
class Grid:
 def __init__(self,shape,kind='rf',corner=False,loss=None):
  self.shape=tuple(shape); self.kind=kind; self.corner=corner
  if kind=='rf':
   self.a,self.L,self.beta,self.delta,self.alpha=(.02525,.0101,.525,.027,.303) if corner else (.025,.01,.5,.03,.3)
   self.k=2*np.pi*30e9/299792458; self.R=.052
  else:
   self.a,self.L,self.beta,self.delta,self.alpha=.0005,.01,5.45721575e-5,(.001 if loss is None else loss),0.
   self.k=2*np.pi/780e-9;self.R=.0101
  self.T=2*self.R;self.shift=np.array([np.pi/self.T,np.pi/self.T,np.pi/self.T if kind=='rf' else self.k]);self.h=np.array([self.T/n for n in shape]);self.axes=[-self.T/2+(np.arange(n)+.5)*h for n,h in zip(shape,self.h)]
  x,y,z=np.ix_(*self.axes);r2=x*x+y*y
  self.mask=(r2<self.a*self.a)&(np.abs(z)<self.L/2);self.ind=np.nonzero(self.mask);self.xyz=np.array([self.axes[i][j] for i,j in enumerate(self.ind)]);self.N=len(self.ind[0]);self.r2=np.sum(self.xyz[:2]**2,axis=0)
  self.chi=-self.beta/(1+1j*self.delta)*self.r2/self.a**2;self.w=self.r2/self.a**2
  self.inc=np.zeros((3,self.N),complex);kvec=self.k*np.array([self.alpha,0,np.sqrt(1-self.alpha**2)]);self.inc[1]=np.exp(1j*(kvec-self.shift)@self.xyz)
  xi=[2*np.pi*fft.fftfreq(n,h)+s for n,h,s in zip(shape,self.h,self.shift)];self.qvec=np.ix_(*xi);q=np.sqrt(sum(v*v for v in self.qvec));K=self.k;R=self.R
  def I(t):return R*np.exp(1j*t*R/2)*np.sinc(t*R/(2*np.pi))
  g=(I(K+q)-I(K-q))/(2j*q)
  self.trans=K*K*g;self.longcorr=-g;self.calls=0
 def action(self,field):
  p=np.zeros((3,)+self.shape,complex);p[(slice(None),)+self.ind]=field.reshape(3,self.N)*self.chi
  f=fft.fftn(p,axes=(1,2,3),workers=3,overwrite_x=True);del p
  dot=sum(self.qvec[i]*f[i] for i in range(3))
  for i in range(3):f[i]=self.trans*f[i]+self.longcorr*self.qvec[i]*dot
  del dot
  self.calls+=1
  return fft.ifftn(f,axes=(1,2,3),workers=3,overwrite_x=True)
 def matvec(self,u):return u-self.action(u)[(slice(None),)+self.ind].ravel()
 def rms(self,arr):return float(np.sqrt(np.sum(np.abs(arr.reshape(3,self.N))**2*self.w)/self.w.sum()))
 def params(self):return {k:getattr(self,k) for k in ('a','L','beta','delta','alpha','k','R','T','kind','corner')}
 def solve(self,name):
  t=time.monotonic();hist=[];b=self.inc.ravel();A=LinearOperator((len(b),len(b)),matvec=self.matvec,dtype=np.complex128)
  u,info=gmres(A,b,x0=b,rtol=2e-10,atol=0,restart=32,maxiter=8,callback=lambda r:hist.append(float(r)),callback_type='pr_norm')
  res=self.matvec(u)-b;print(name,'N',self.N,'iters',len(hist),'info',info,'rms',self.rms(res),'sec',time.monotonic()-t,flush=True)
  assert info==0,(name,info)
  sc=self.action(u);self.save(name,u,sc,hist,info,res)
 def save(self,name,u,sc,hist,info,res):
  r=(np.arange(20)+.5)*self.a/20;z=-self.L/2+(np.arange(16)+.5)*self.L/16;ph=np.arange(128)*2*np.pi/128;rr,pp,zz=np.meshgrid(r,ph,z,indexing='ij');pts=np.array([rr*np.cos(pp),rr*np.sin(pp),zz]);xyz=pts.reshape(3,-1);ix=(xyz+self.T/2)/self.h[:,None]-.5
  def interp(v):return map_coordinates(v.real,ix,order=3,mode='wrap')+1j*map_coordinates(v.imag,ix,order=3,mode='wrap')
  vals=np.stack([interp(sc[i]) for i in range(3)])*np.exp(1j*self.shift@xyz)
  vals[1]+=np.exp(1j*self.k*(self.alpha*xyz[0]+np.sqrt(1-self.alpha**2)*xyz[2]));vals=vals.reshape((3,)+rr.shape)
  pol=np.stack([vals[0]*np.cos(pp)+vals[1]*np.sin(pp),-vals[0]*np.sin(pp)+vals[1]*np.cos(pp),vals[2]])
  fm=fft.fft(pol,axis=2)/len(ph);modes=np.arange(-14,15) if self.corner else (np.arange(-12,14) if self.kind=='rf' else np.array([-1,1]));modal=fm[:,:,modes%len(ph),:].transpose(2,0,1,3)
  other=np.ones(len(ph),bool);other[modes%len(ph)]=False;ww=(r/self.a)**3;tail=np.sqrt(np.sum(abs(fm[:,:,other,:])**2*ww[None,:,None,None])/(ww.sum()*len(z)))
  np.savez_compressed(OUT/f'{name}_grid.npz',shape=self.shape,shift=self.shift,field_envelope=u.reshape(3,self.N),mask_flat_index=np.ravel_multi_index(self.ind,self.shape),params_json=json.dumps(self.params()),gmres_history=hist,global_eta_upper_certified=False)
  np.savez_compressed(OUT/f'{name}_modal.npz',m_orders=modes,E_r=modal[:,0],E_phi=modal[:,1],E_z=modal[:,2],radius_nodes_m=r,z_nodes_m=z,global_eta_upper_certified=False,modal_samples_only=True,params_json=json.dumps(self.params()))
  diag={'name':name,'shape':self.shape,'physical_cells':self.N,'iterations':len(hist),'matvec_calls':self.calls,'gmres_info':int(info),'grid_weighted_residual_V_m':self.rms(res),'modal_tail_diagnostic_V_m':float(tail),'max_field_on_grid_V_m':float(np.max(np.linalg.norm(u.reshape(3,-1),axis=0))),'params':self.params(),'scope':'FFT midpoint collocation; no continuum or off-grid certification; optical shifted carrier band is incomplete'}
  (OUT/f'{name}_diagnostics.json').write_text(json.dumps(diag,indent=2)+'\n')
if __name__=='__main__':
 cases=[('RF48',(48,48,48),'rf',False,None),('RF80',(80,80,80),'rf',False,None),('RF128',(128,128,128),'rf',False,None),('RF_CORNER96',(96,96,96),'rf',True,None),('OPTICAL192',(192,192,32),'opt',False,.001),('OPTICAL320',(320,320,48),'opt',False,.001),('OPTICAL_LOSSLESS320',(320,320,48),'opt',False,0.)]
 for name,shape,kind,corner,loss in cases:
  if len(sys.argv)>1 and name not in sys.argv[1:]:continue
  obj=Grid(shape,kind,corner,loss);obj.solve(name);del obj
