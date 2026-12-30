#!/usr/bin/env python3
"""Original optical cylinder, finite selected +/- carrier bands, exact axial
material matrix (formula, binary64 evaluation), transverse midpoint FFT.
Not a complete-spectrum or certified continuum solution. Local NumPy/SciPy."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy import fft
from scipy.sparse.linalg import gmres,LinearOperator
from pathlib import Path
import json,time,sys
O=Path(__file__).resolve().parents[1]/'results'

def run(N,H,delta):
 a=.0005; L=.01; T=.0202; R=T/2; beta=5.45721575e-5;k=2*np.pi/780e-9
 h=T/N; x=-T/2+(np.arange(N)+.5)*h; X,Y=np.meshgrid(x,x,indexing='ij'); idx=np.where(X*X+Y*Y<a*a); n=len(idx[0]);r2=(X[idx]**2+Y[idx]**2)/a**2
 # +k exactly on chosen lattice, -k nearest lattice index. Both are in one twist space.
 nplus=round(k*T/(2*np.pi));sz=k-2*np.pi*nplus/T;nminus=round((-k-sz)*T/(2*np.pi));offs=np.arange(-H,H+1);j=np.r_[nminus+offs,nplus+offs];qz=2*np.pi*j/T+sz; nz=len(j)
 W=(L/T)*np.sinc((j[:,None]-j[None,:])*L/T); v=(L/T)*np.sinc((j-nplus)*L/T)
 xyshift=np.pi/T;q=2*np.pi*fft.fftfreq(N,h)+xyshift; Q=np.ix_(q,q,qz);absq=np.sqrt(sum(t*t for t in Q))
 def I(t):return R*np.exp(1j*t*R/2)*np.sinc(t*R/(2*np.pi))
 g=(I(k+absq)-I(k-absq))/(2j*absq);trans=k*k*g;inc=np.zeros((3,n,nz),complex);inc[1]=np.exp(-1j*xyshift*(X[idx]+Y[idx]))[:,None]*v
 chi=-beta/(1+1j*delta)*r2;calls=0
 def action(p,full=False):
  nonlocal calls
  p=p.reshape(3,n,nz);grid=np.zeros((3,N,N,nz),complex);grid[:,idx[0],idx[1],:]=p
  f=fft.fft2(grid,axes=(1,2),workers=2,overwrite_x=True);del grid
  dot=sum(Q[i]*f[i] for i in range(3))
  for i in range(3):f[i]=trans*f[i]-g*Q[i]*dot
  del dot;calls+=1
  if full:return f/(N*N)
  e=fft.ifft2(f,axes=(1,2),workers=2,overwrite_x=True)
  return e[:,idx[0],idx[1],:]
 def matvec(p):return p-(action(p)@W*chi[None,:,None]).ravel()
 b=(inc*chi[None,:,None]).ravel();hist=[];t=time.monotonic();A=LinearOperator((b.size,b.size),matvec=matvec,dtype=complex)
 p,info=gmres(A,b,rtol=1e-11,atol=0,restart=24,maxiter=5,callback=lambda r:hist.append(float(r)),callback_type='pr_norm');assert info==0,info
 res=np.linalg.norm(matvec(p)-b)/np.linalg.norm(b);s=action(p);m=nz//2
 # Compare backwards vs forwards in selected scattered-field coefficient norm over whole cube.
 f=action(p,True);en=np.sum(abs(f)**2,axis=(0,1,2));back=float(en[:m].sum());forward=float(en[m:].sum());
 # Evaluate both band coefficients at original transverse interior points, storing spectra.
 name=f'OPT2B_{N}_{H}_D{int(delta*1000)}';np.savez_compressed(O/f'{name}.npz',N=N,H=H,delta=delta,j=j,qz=qz,xyshift=xyshift,zshift=sz,xy_nodes_m=x,mask_i=idx[0],mask_j=idx[1],polarization_band_coefficients=p.reshape(3,n,nz),scattered_band_samples=s,scattered_fourier_coefficients=f,gmres_history=hist)
 d=dict(name=name,scope='two selected +/- carrier bands; exact axial coupling formula evaluated in binary64; transverse midpoint; not full spectrum, reflection coefficient, or certified continuum residual',interior_xy_cells=n,selected_z_modes=nz,forward_index=nplus,backward_index=nminus,backward_wavenumber_detuning_rad_m=float(qz[H]+k),relative_projected_residual=float(res),gmres_iterations=len(hist),matvec_calls=calls,selected_scattered_backward_to_forward_coefficient_power=back/forward,elapsed_s=time.monotonic()-t,complete_continuum_certified=False)
 (O/f'{name}.json').write_text(json.dumps(d,indent=2)+'\n');print(json.dumps(d),flush=True)
if __name__=='__main__':
 for N,H,delta in [(128,8,0.),(192,12,0.),(192,12,.001)]:run(N,H,delta)
