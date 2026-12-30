#!/usr/bin/env python3
"""Auxiliary T3 FFT vector Maxwell test. Does NOT certify outgoing free-space Maxwell scattering."""
from pathlib import Path
import json,time,sys
import numpy as np
from scipy.sparse.linalg import LinearOperator,gmres
start=time.monotonic()
HERE=Path(__file__).resolve().parent
DEFAULT=HERE.parent/'R50_EXTENSION'/'R50_GAUSS_PROJECTED_T3_FIELD.npz'
if not DEFAULT.exists():DEFAULT=Path('/mnt/data/qlens_r50_analysis/R50_GAUSS_PROJECTED_T3_FIELD.npz')
source=Path(sys.argv[1]) if len(sys.argv)>1 else DEFAULT
z=np.load(source)
chi=z['chi'];inc=z['E_inc'];shape=chi.shape;h=.0025
k0=2*np.pi*30e9/299792458.
ks=np.meshgrid(*[2*np.pi*np.fft.fftfreq(n,d=h) for n in shape],indexing='ij');k2=sum(k*k for k in ks)
beta=k2-k0*k0
print('minimum vacuum denominator',np.min(abs(beta)),flush=True)
def green(v):
 ft=np.fft.fftn(v,axes=(0,1,2));dot=sum(ks[j]*ft[...,j] for j in range(3))
 mult=np.zeros_like(dot); np.divide(dot,k2,out=mult,where=k2>0)
 parallel=np.stack([k*mult for k in ks],axis=-1)
 return np.fft.ifftn(-parallel/k0**2+(ft-parallel)/beta[...,None],axes=(0,1,2))
b=k0*k0*green(chi[...,None]*inc)
print('rhs norm',np.linalg.norm(b),flush=True)
N=chi.size*3
A=LinearOperator((N,N),matvec=lambda x:(x.reshape((*shape,3))-k0*k0*green(chi[...,None]*x.reshape((*shape,3)))).ravel(),dtype=np.complex128)
hist=[]
def cb(v):
 hist.append(float(v))
 if len(hist)%20==0:print('iteration',len(hist),'relative',hist[-1], 'sec',round(time.monotonic()-start,1),flush=True)
sol,info=gmres(A,b.ravel(),x0=z['W_gaussian'].ravel(),rtol=1e-12,atol=0,restart=35,maxiter=12,callback=cb,callback_type='pr_norm')
W=sol.reshape((*shape,3));E=inc+W
int_resid=W-k0*k0*green(chi[...,None]*E)
int_rel=np.linalg.norm(int_resid)/np.linalg.norm(b)
int_abs_max=float(np.max(np.linalg.norm(int_resid.reshape((*shape,3)),axis=-1)))
int_rms=float(np.sqrt(np.mean(np.linalg.norm(int_resid.reshape((*shape,3)),axis=-1)**2)))
fw=np.fft.fftn(W,axes=(0,1,2));dot=sum(ks[j]*fw[...,j] for j in range(3))
cc=np.fft.ifftn(np.stack([k2*fw[...,j]-ks[j]*dot for j in range(3)],axis=-1),axes=(0,1,2))
R=cc-k0*k0*(W+chi[...,None]*E)
mask=abs(chi)>0
mag=np.linalg.norm(R[mask],axis=-1)
print('FINAL info',info,'iterations',len(hist),'integral rel',int_rel,'int max',int_abs_max,'int rms',int_rms,'curlRMS',np.sqrt(np.mean(mag**2)),'curlMax',mag.max(),'sec',round(time.monotonic()-start,1),flush=True)
out=Path(__file__).parent
np.savez_compressed(out/'R51_T3_FULLCURL_SOLUTION.npz',W_periodic_scattered=W,fullcurl_R=R,integral_residual=int_resid,chi=chi,incident_sample=inc)
summary={'model':'T3 auxiliary periodic full-vector curlcurl Maxwell','source_R50':source.name,'grid_shape':shape,'grid_step_m':h,'k0_inv_m':k0,'smallest_vacuum_transverse_denominator_m_minus2':float(np.min(abs(beta))),'gmres_info':int(info),'iterations':len(hist),'integral_residual_relative_norm':float(int_rel),'integral_residual_max_V_per_m':int_abs_max,'integral_residual_rms_V_per_m':int_rms,'history':hist,'plasma_curl_rms_V_per_m3':float(np.sqrt(np.mean(mag**2))),'plasma_curl_max_V_per_m3':float(mag.max()),'plasma_normalized_curl_rms_V_per_m':float(np.sqrt(np.mean(mag**2))/k0**2),'elapsed_seconds':time.monotonic()-start,'physical_outgoing_maxwell_certified':False}
(out/'R51_T3_FULLCURL_CERT.json').write_text(json.dumps(summary,indent=2)+'\n')
