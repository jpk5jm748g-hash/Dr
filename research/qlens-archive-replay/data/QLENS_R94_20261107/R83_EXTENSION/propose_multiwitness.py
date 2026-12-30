#!/usr/bin/env python3
"""Numerical proposal: simultaneous local-PDE Maxwell weak-moment correction.
This stage is NOT an outgoing Maxwell certificate. The saved coefficients are
independently checked using exact Fraction polynomial integrations.
"""
import numpy as np
from scipy.special import eval_chebyt
from numpy.polynomial import chebyshev as C
from numpy.polynomial.legendre import leggauss
from pathlib import Path
import json,time
HERE=Path(__file__).parent
BASE=HERE.parent if (HERE.parent/'R81_EXTENSION').is_dir() else HERE/'QLENS_R82_20261106'
ORIGINAL=BASE/'R81_EXTENSION/R81_TE0_18x12_DUAL_REPAIRED.npz'
ARR=np.load(ORIGINAL)['E_phi']
Nx,Ny=ARR.shape
print('orig shape', ARR.shape, flush=True)
A=4/(.025**2); B=4/(.01**2); k=2*np.pi*30e9/299792458
chi0=-.5/(1+.03j)
n=56
xx,wx=leggauss(n); x=(xx+1)/2; wx=wx/2
z,wz=leggauss(n)
Tx=np.empty((Nx,n)); dTx=np.empty_like(Tx); d2Tx=np.empty_like(Tx)
Ty=np.empty((Ny,n)); d2Ty=np.empty_like(Ty)
for i in range(Nx):
    co=np.eye(1,Nx,i).ravel()
    Tx[i]=C.chebval(2*x-1,co)
    dTx[i]=2*C.chebval(2*x-1,C.chebder(co,1))
    d2Tx[i]=4*C.chebval(2*x-1,C.chebder(co,2))
for j in range(Ny):
    co=np.eye(1,Ny,j).ravel()
    Ty[j]=C.chebval(z,co)
    d2Ty[j]=C.chebval(z,C.chebder(co,2))
# p q maps to exact (compact support) test W=(1-x)^2(1-y^2)^2 T_p(2x-1)T_q(y)(1+i y)
# numerator N=sum c_ij S_pq,ij
moment={} 
for p in range(8):
  for q in range(5):
    R=(1-x)**2*eval_chebyt(p,2*x-1)
    Z=(1-z*z)**2*eval_chebyt(q,z)
    wxR=wx*x*R
    wzZ=wz*Z*(1-1j*z)
    Rad=(wxR[:,None]*(A*(x*d2Tx+2*dTx) + k*k*(1+chi0*x)*Tx).T).sum(axis=0)
    RadM=(wxR[:,None]*Tx.T).sum(axis=0)
    z0=(wzZ[:,None]*Ty.T).sum(axis=0)
    z2=(wzZ[:,None]*d2Ty.T).sum(axis=0)
    moment[p,q]=(Rad[:,None]*z0[None,:] + B*RadM[:,None]*z2[None,:]).flatten()
train=[(p,q) for p in range(5) for q in range(3)]
test=[(p,q) for p in range(8) for q in range(5) if (p,q) not in train]
S=np.array([moment[pq] for pq in train])
vec=ARR.flatten()
old=S@vec
print('s singular values',np.linalg.svd(S,compute_uv=False),flush=True)
delta=np.linalg.lstsq(S,-old,rcond=1e-13)[0]
new=vec+delta
post=S@new
print('train |moment| orig max',np.abs(old).max(),'new max',np.abs(post).max(), 'norm of coefficients',np.linalg.norm(delta),flush=True)
inds=lambda arr:[(p,q,float(np.abs(moment[p,q]@arr))) for p,q in test]
ho_old=sorted(inds(vec),key=lambda row:-row[2])[:15]
ho_new=sorted(inds(new),key=lambda row:-row[2])[:15]
print('holdout old',ho_old[:8],flush=True)
print('holdout new',ho_new[:8],flush=True)
new_arr=new.reshape(Nx,Ny)
D={k:np.load(ORIGINAL)[k] for k in np.load(ORIGINAL).files}
D['E_phi']=new_arr
D['notes']=np.array('R83 15 compact-support Maxwell-PDE weak moments numerically cancelled, separate exact rational replay. This is NOT a 27-mode continuum Maxwell residual certificate.')
out=HERE/'R83_TE0_18x12_15MOMENT_REPAIRED.npz'
np.savez_compressed(out,**D)
(HERE/'R83_NUMERICAL_PROPOSAL.json').write_text(json.dumps({'source':str(ORIGINAL),'shape':[Nx,Ny], 'train':train,'s_singular_values':[float(v) for v in np.linalg.svd(S,compute_uv=False)],'original_train_magnitudes':[float(abs(u)) for u in old],'new_train_magnitudes':[float(abs(u)) for u in post], 'delta_coeff_l2':float(np.linalg.norm(delta)),'largest_holdouts_old':ho_old,'largest_holdouts_new':ho_new,'scope':'Numerical proposal only. Independent Fraction verification required; not a full-wave Maxwell certificate.'},indent=2))
print('saved',out,flush=True)
