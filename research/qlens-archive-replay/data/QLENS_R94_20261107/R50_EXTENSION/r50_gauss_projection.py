#!/usr/bin/env python3
"""R50: finite-cylinder Gauss-law constructive correction.
The continuum theorem is on R^3. This test is a *separate* periodic T^3 Fourier
realization using archived R46 1376-cell data; it is NOT a free-space Maxwell certificate.
"""
from pathlib import Path
import json, numpy as np
from scipy.spatial import cKDTree

HERE=Path(__file__).resolve().parent
BASE=HERE.parent if (HERE.parent/'R46_EXTENSION/R46_COARSE_PHYSICAL_LIFT_INPUT.npz').exists() else HERE/'QLENS_R48_20261101'
SRC=BASE/'R46_EXTENSION/R46_COARSE_PHYSICAL_LIFT_INPUT.npz'
z=np.load(SRC); pts=z['cell_centers_m']; w=z['scattered_E_coefficient']
a=.025;L=.01;beta=.5;delta=.03;c=299792458.;freq=30e9;k0=2*np.pi*freq/c
kap=beta/abs(1+1j*delta)
# Q-LENS R46 grid spacing; 3-torus is only a computational phase domain
h=float(z['h_m']);shape=(64,64,24)
axes=[(np.arange(n)-n/2+.5)*h for n in shape]
X,Y,Z=np.meshgrid(*axes,indexing='ij');R=np.sqrt(X**2+Y**2)
coords=np.stack([X.ravel(),Y.ravel(),Z.ravel()],axis=-1)
# Gaussian reconstruction of the archived field on a periodic FFT workbox
K=64
D,indices=cKDTree(pts).query(coords,k=K,workers=-1)
weight=np.exp(-.5*(D/h)**2);weight/=np.maximum(weight.sum(axis=1,keepdims=True),1e-260)
W=np.einsum('nk,nkj->nj',weight,w[indices],optimize=True).reshape((*shape,3))
# Smooth exterior localization; this agrees with Gaussian interpolation in the physical cylinder.
tr=np.maximum(R-a,0)/.006;tz=np.maximum(np.abs(Z)-L/2,0)/.006
W*=np.exp(-np.minimum(tr**4+tz**4,700))[...,None]
chi=np.where((R<a)&(np.abs(Z)<L/2), -beta*(R/a)**2/(1+1j*delta),0j)
Einc=np.zeros((*shape,3),dtype=complex)
Einc[...,1]=np.exp(1j*(.3*k0*X+np.sqrt(1-.3**2)*k0*Z))
b=W+chi[...,None]*(Einc+W)

def projector(U):
    fu=np.fft.fftn(U,axes=(0,1,2))
    kv=[2*np.pi*np.fft.fftfreq(n,d=h) for n in shape]
    kx,ky,kz=np.meshgrid(*kv,indexing='ij')
    dot=kx*fu[...,0]+ky*fu[...,1]+kz*fu[...,2]
    k2=kx*kx+ky*ky+kz*kz
    out=np.empty_like(fu)
    inv=np.divide(dot,k2,out=np.zeros_like(dot),where=k2>0)
    out[...,0]=kx*inv;out[...,1]=ky*inv;out[...,2]=kz*inv
    return np.fft.ifftn(out,axes=(0,1,2))

Pb=projector(b);norm_pb=np.linalg.norm(Pb.ravel())
xi=np.zeros_like(b);records=[]
for n in range(28):
    new=Pb-projector(chi[...,None]*xi)
    rel=np.linalg.norm((new-xi).ravel())/norm_pb
    # xi now includes n+1 applications; error bound ||xi_exact-xi_n|| / ||Pb|| <= kap^(n+1)/(1-kap)
    records.append({'iteration':n+1,'relative_displacement_divergence_residual':float(rel),
                    'theoretical_residual_ratio_bound':float(kap**n),
                    'theoretical_field_error_ratio_bound':float(kap**(n+1)/(1-kap))})
    xi=new
q=b-(1+chi[...,None])*xi
p=projector(q)
final_norm=np.linalg.norm(p.ravel())/norm_pb
# In numerical periodic setting, exact Galerkin Gauss law is P[q]=0 in limit.
result={'source':'R46 original NPZ with 1376 complex E-scattered coefficient cells',
'continuum_exact_theorem':'R^3 Helmholtz projection contraction for chi finite-cylinder; real-space boundary and radiation remain separate',
'periodic_discretization':'T3 auxiliary FFT box, not physical free-space far-field solution',
'grid_shape':shape,'grid_step_m':h,'box_lengths_m':[n*h for n in shape],
'number_original_cells':len(pts),'physical_epsilon_min_real':float(1-beta/(1+delta**2)),
'physical_chi_max':float(kap),'norm_Pb_sample_units':float(norm_pb),
'iterations':records,'final_relative_Hminus1_Gauss_residual':float(final_norm),
'continuum_field_error_bound_at_N20_relative':float(kap**20/(1-kap)),
'continuum_Hminus1_residual_at_N20_relative':float(kap**20),
'measured_hardware':False, 'full_curl_Maxwell_certified':False}
(HERE/'R50_GAUSS_PROJECTION_CERT.json').write_text(json.dumps(result,indent=2)+'\n')
print('kap=',kap,'eps_min=',result['physical_epsilon_min_real'])
for rec in records:
 if rec['iteration'] in (1,3,5,10,15,20,25,28):print(rec)
print('fin',final_norm)
np.savez_compressed(HERE/'R50_GAUSS_PROJECTED_T3_FIELD.npz',chi=chi, W_gaussian=W, E_inc=Einc, correction_grad=xi, **{'source_note': 'T3 auxiliary computational field, not R3 Maxwell field'})
