#!/usr/bin/env python3
"""Q-LENS R67: executed nonzero cylindrical Fourier modes using outgoing free-space
Maxwell charge formulation. NOT validated interval continuum residual certification.

Original cylinder and chi(r). P=chi E, interpolation in E cylindrical m-components.
Volume Green k^2 G P + grad G div P and surface -grad G (P dot n).
Surfaces side and +/- end disks are evaluated explicitly.
Numerical Nyström collocation at 10x8 midcell grid; tensor cubic cardinal splines.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
from pathlib import Path
import argparse,json, time
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import CubicSpline
from scipy.special import jv
from scipy.linalg import solve

OUT=Path(__file__).resolve().parent
A=0.025; L=0.01; BETA=0.5; DELTA=0.03; C=np.pi*A*A*L*BETA/(2*DELTA)
K=2*np.pi*30e9/299792458
DX=0.3; DZ=np.sqrt(0.91)

def chi(r):return (-BETA/(1+1j*DELTA))*(np.asarray(r)/A)**2

def dchi(r):return (-2*BETA/(1+1j*DELTA))*np.asarray(r)/(A*A)

def gl(n):
 x,w=leggauss(n);return (x+1)/2,w/2

class Problem:
 def __init__(self,nr=10,nz=8):
  self.nr=nr;self.nz=nz;self.n=nr*nz
  self.er=np.linspace(0,A,nr+1);self.ez=np.linspace(-L/2,L/2,nz+1)
  self.rlo=np.repeat(self.er[:-1],nz);self.rhi=np.repeat(self.er[1:],nz)
  self.zlo=np.tile(self.ez[:-1],nr);self.zhi=np.tile(self.ez[1:],nr)
  self.r=(self.rlo+self.rhi)/2;self.z=(self.zlo+self.zhi)/2
  self.rn=(self.er[:-1]+self.er[1:])/2;self.zn=(self.ez[:-1]+self.ez[1:])/2
  self.rcard=CubicSpline(self.rn,np.eye(nr),axis=0)
  self.zcard=CubicSpline(self.zn,np.eye(nz),axis=0)
 def basis(self,r,z,dr=0,dz=0):
  r=np.atleast_1d(np.asarray(r,dtype=float));z=np.atleast_1d(np.asarray(z,dtype=float))
  ar=self.rcard(r,nu=dr).reshape(-1,self.nr)
  az=self.zcard(z,nu=dz).reshape(-1,self.nz)
  return (ar[:,:,None]*az[:,None,:]).reshape(-1,self.n)
 def incident(self,m,r,z):
  X=DX*K*np.asarray(r)
  # Jacobi-Anger expansion exp(i X cos phi) = sum i^n J_n(X) exp(i n phi)
  fminus=(1j)**(m-1)*jv(m-1,X)
  fplus =(1j)**(m+1)*jv(m+1,X)
  phase=np.exp(1j*K*DZ*np.asarray(z))
  return np.stack(((fminus-fplus)/(2j)*phase,(fminus+fplus)/2*phase,np.zeros(np.shape(r),complex)),axis=-1)
 def volume_sources(self,q):
  t,w=gl(q);rp=self.rlo[:,None]+(self.rhi-self.rlo)[:,None]*t[None,:]
  zp=self.zlo[:,None]+(self.zhi-self.zlo)[:,None]*t[None,:]
  wr=(self.rhi-self.rlo)[:,None]*w[None,:]
  wz=(self.zhi-self.zlo)[:,None]*w[None,:]
  r=np.broadcast_to(rp[:,:,None],(self.n,q,q)).ravel()
  z=np.broadcast_to(zp[:,None,:],(self.n,q,q)).ravel()
  measure=np.broadcast_to(wr[:,:,None]*wz[:,None,:],(self.n,q,q)).ravel()*r
  B=self.basis(r,z);Br=self.basis(r,z,dr=1);Bz=self.basis(r,z,dz=1)
  c=chi(r)
  return dict(r=r,z=z,measure=measure,PB=(c[:,None]*B),
              DR=( (dchi(r)+c/r)[:,None]*B+c[:,None]*Br),
              DP=(c/r)[:,None]*B,DZ=c[:,None]*Bz)
 def side_sources(self,q):
  t,w=gl(q)
  z=(self.ez[:-1,None]+(self.ez[1:]-self.ez[:-1])[:,None]*t[None,:]).ravel()
  wt=np.broadcast_to((self.ez[1:]-self.ez[:-1])[:,None]*w[None,:],(self.nz,q)).ravel()*A
  r=np.full_like(z,A)
  return dict(r=r,z=z,PB=chi(A)*self.basis(r,z),measure=wt)
 def end_sources(self,q):
  t,w=gl(q)
  rr=(self.er[:-1,None]+(self.er[1:]-self.er[:-1])[:,None]*t[None,:]).ravel()
  wt=(np.broadcast_to((self.er[1:]-self.er[:-1])[:,None]*w[None,:],(self.nr,q))*rr.reshape(self.nr,q)).ravel()
  rr=np.tile(rr,2)
  wt=np.concatenate((wt,wt))
  zz=np.concatenate((np.full(len(rr)//2,L/2),np.full(len(rr)//2,-L/2)))
  signs=np.concatenate((np.ones(len(rr)//2),-np.ones(len(rr)//2)))
  return dict(r=rr,z=zz,PB=(signs*chi(rr))[:,None]*self.basis(rr,zz),measure=wt)

def green_fourier(ro,zo,r,z,phi,modes,need_kG=True):
  """Return angular integral exp(im phi) of k2*G, k2*cosG, k2*sinG, and grad G.
  Angular trapezoid at phi_j=2pi(j+1/2)/N: numerically evaluated, not certified.
  """
  phases=(np.arange(phi)+0.5)*2*np.pi/phi
  cp=np.cos(phases);sp=np.sin(phases)
  dx=ro-r[:,None]*cp[None,:]
  dy=-r[:,None]*sp[None,:]
  dz=(zo-z)[:,None]
  rr=np.sqrt(dx*dx+dy*dy+dz*dz)
  e=np.exp(1j*K*rr)
  gf=e/(4*np.pi*rr)
  hcoef=gf*(1j*K*rr-1)/rr**2
  arr=[K*K*gf, K*K*gf*cp[None,:],K*K*gf*sp[None,:],hcoef*dx,hcoef*dy,hcoef*dz]
  res=[]
  for value in arr:
   ft=np.fft.ifft(value,axis=1)[:,modes].T
   res.append((2*np.pi*np.exp(1j*np.pi*modes/phi))[:,None]*ft)
  return res

def make_operator(problem, ro, zo, q=3, phi=64, modes=np.arange(14), log_every=20):
  n=problem.n; modes=np.asarray(modes,int)
  sm=problem.volume_sources(q);side=problem.side_sources(q);ends=problem.end_sources(q)
  ns=len(ro); nm=len(modes)
  V=np.zeros((nm,3*ns,3*n),dtype=np.complex128)
  w=sm['measure']; W=sm['PB']*w[:,None]; D_R=sm['DR']*w[:,None];D_P=sm['DP']*w[:,None];D_Z=sm['DZ']*w[:,None]
  SB=side['PB']*side['measure'][:,None];EB=ends['PB']*ends['measure'][:,None]
  for j,(rv,zv) in enumerate(zip(ro,zo)):
   kg,kgc,kgs,hx,hy,hz=green_fourier(rv,zv,sm['r'],sm['z'],phi,modes)
   sh=green_fourier(rv,zv,side['r'],side['z'],phi,modes)[3:]
   eh=green_fourier(rv,zv,ends['r'],ends['z'],phi,modes)[3:]
   T=np.zeros((nm,3,3,n),complex)
   # radial E -> full divergence and polar-basis vector components
   T[:,0,0,:] = kgc@W+hx@D_R-sh[0]@SB
   T[:,1,0,:] = kgs@W+hy@D_R-sh[1]@SB
   T[:,2,0,:] = hz@D_R-sh[2]@SB
   # azimuthal E -> Fourier angular divergence i*m P_phi/r
   T[:,0,1,:] = -kgs@W + 1j*modes[:,None]*(hx@D_P)
   T[:,1,1,:] =  kgc@W + 1j*modes[:,None]*(hy@D_P)
   T[:,2,1,:] = 1j*modes[:,None]*(hz@D_P)
   # axial E -> z-divergence and top/bottom flux
   T[:,0,2,:] = hx@D_Z-eh[0]@EB
   T[:,1,2,:] = hy@D_Z-eh[1]@EB
   T[:,2,2,:] = kg@W+hz@D_Z-eh[2]@EB
   for a in range(3):
    for b in range(3):
     V[:,a*ns+j,b*n:(b+1)*n]=T[:,a,b,:]
   if log_every and (j+1)%log_every==0:print('row',j+1,'of',ns,'quadrature',q,phi,flush=True)
  return V

def solve_modes(prob,q=3,phi=64,mode_max=13):
 ms=np.arange(mode_max+1)
 V=make_operator(prob,prob.r,prob.z,q,phi,ms)
 n=prob.n
 saved=np.zeros((len(ms),3,n),complex)
 lin=[];blocks=[]
 for j,m in enumerate(ms):
  rhs=prob.incident(int(m),prob.r,prob.z).T.reshape(3*n)
  mat=np.eye(3*n)-V[j]
  u=solve(mat,rhs,assume_a='gen',check_finite=True)
  res=np.linalg.norm(mat@u-rhs)/max(np.linalg.norm(rhs),1e-30)
  saved[j]=u.reshape(3,n)
  lin.append(float(res))
  blocks.append(float(np.linalg.cond(mat)))
  print('mode',m,'incident',np.linalg.norm(rhs),'linear residual',res,flush=True)
 return ms,saved,np.asarray(lin),np.asarray(blocks),V

def check_reflection(modevals,vals):
  allm=np.arange(-13,14)
  ret=np.zeros((len(allm),3,vals.shape[-1]),complex)
  for i,m in enumerate(allm):
   if m>=0:ret[i]=vals[m]
   else:ret[i]=vals[-m]*np.array([-1,1,-1])[:,None]
  return ret

def sample_residual(prob, modes, sol, q=3, phi=64, nodes=2):
  x,w=gl(nodes);rr=[];zz=[];vol=[]
  for ix in range(prob.n):
   for i in range(nodes):
    for j in range(nodes):
     rv=prob.rlo[ix]+(prob.rhi[ix]-prob.rlo[ix])*x[i]
     zv=prob.zlo[ix]+(prob.zhi[ix]-prob.zlo[ix])*x[j]
     rr.append(rv);zz.append(zv)
     vol.append(2*np.pi*rv*(prob.rhi[ix]-prob.rlo[ix])*(prob.zhi[ix]-prob.zlo[ix])*w[i]*w[j])
  rr=np.asarray(rr);zz=np.asarray(zz);vol=np.asarray(vol)
  ms=np.asarray(modes,dtype=int)
  V=make_operator(prob,rr,zz,q,phi,ms,log_every=40)
  B=prob.basis(rr,zz)
  diag=[]
  vals=[]
  for j,m in enumerate(ms):
   fields=(B@sol[j].T).T.reshape(-1)
   rhs=prob.incident(int(m),rr,zz).T.reshape(-1)
   resid=rhs+V[j]@sol[j].reshape(-1)-fields
   resid=resid.reshape(3,-1)
   weight=(BETA/DELTA)*(rr/A)**2
   residual_weighted=np.sum(vol[None,:]*weight[None,:]*abs(resid)**2)/C
   mult=1 if m==0 else 2
   diag.append(float(np.sqrt(residual_weighted)))
   vals.append(float(mult*residual_weighted))
   print('sample',m,'weighted eta',diag[-1],'quadrature only, NOT certified',flush=True)
  return dict(samples=len(rr),mode_m=ms.tolist(), per_mode_eta_diagnostic=diag,weighted_full_27_modes_diagnostic_V_m=float(np.sqrt(sum(vals))), symmetry_mirror_negative= True,quadrature_order=q,azimuth_nodes=phi,rigorous_upper_bound=False)

def main():
 par=argparse.ArgumentParser()
 par.add_argument('--q',type=int,default=3)
 par.add_argument('--phi',type=int,default=64)
 par.add_argument('--qcheck',type=int,default=4)
 par.add_argument('--phicheck',type=int,default=96)
 par.add_argument('--mode-max',type=int,default=13)
 par.add_argument('--nr',type=int,default=10)
 par.add_argument('--nz',type=int,default=8)
 par.add_argument('--skip-check',action='store_true')
 par.add_argument('--nodes',type=int,default=2)
 args=par.parse_args()
 tic=time.time();prob=Problem(args.nr,args.nz)
 print('building physical outgoing cylindrical full-vector Maxwell',flush=True)
 modes,sol,lin,conds,V=solve_modes(prob,args.q,args.phi,args.mode_max)
 np.savez_compressed(OUT/'R67_ALL_NONNEGATIVE_MODES_SOLUTION.npz', m_nonnegative=modes,E_r=sol[:,0],E_phi=sol[:,1],E_z=sol[:,2],r_nodes=prob.rn,z_nodes=prob.zn, rlo=prob.rlo,rhi=prob.rhi,zlo=prob.zlo,zhi=prob.zhi,
  linear_residuals=lin, matrix_condition_numbers=conds, description=np.array('Outgoing Maxwell charge formulation, 3-component 2D collocation; numerical diagnostic only, no interval rigorous certificate'))
 results={'model':'full outgoing Maxwell with exact cylindrical Fourier separation and explicit distributional volume charge / lateral and end surface charge',
   'modes_computed_nonnegative':modes.tolist(), 'additional_negative_modes_by_mirror_symmetry':list(range(-args.mode_max,0)),
   'number_complex_unknowns_per_mode':3*prob.n,
   'finite_volume_spline_collocation':True,'real_cylinder':True,'chi_identical_to_R66':True,
   'volume_quad':args.q,'angular_midpoints':args.phi,
   'linear_residuals':lin.tolist(),'matrix_condition_numbers':conds.tolist(),
   'exact_continuum_rigorous_upper_bound':False,'target_eta_V_m':1e-5}
 if not args.skip_check:
  print('evaluating independent off-grid residual samples',flush=True)
  results['off_grid']=sample_residual(prob,modes,sol,args.qcheck,args.phicheck,args.nodes)
 results['runtime_s']=time.time()-tic
 (OUT/'R67_NUMERICAL_RESULT.json').write_text(json.dumps(results,indent=2)+'\n')
 print(json.dumps(results,indent=2),flush=True)

if __name__=='__main__':main()
