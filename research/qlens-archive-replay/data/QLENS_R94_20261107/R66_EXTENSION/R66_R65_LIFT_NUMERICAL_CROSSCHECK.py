#!/usr/bin/env python3
"""Non-certified quadrature diagnostic of R65 axis-lifted R64 stored m0 trial.
Uses exact m0 cylindrical Maxwell reduction, independent off-center Gauss rule.
This is NOT an interval enclosure of continuum eta_w.
"""
from __future__ import annotations
import json,sys,time
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import jv
ROOT=Path(__file__).resolve().parent
BASE=ROOT/'src' if (ROOT/'src'/'R64_EXTENSION').is_dir() else ROOT.parent
sys.path.insert(0,str(BASE/'R64_EXTENSION'))
from r64_te0_elliptic import A,L,BETA,DELTA,K,DX,DZ,C,mode_kernel,gauss01,grid
z=np.load(BASE/'R64_EXTENSION'/'R64_TE0_HIGH_ORDER_SOLUTION.npz')
rlo,rhi,zlo,zhi,r,zpos=[z[key] for key in ('rlo','rhi','zlo','zhi','r','z')]
p=z['p_phi0']; chi=z['chi']; nv=len(p)

def self_weighted(ri,zi,cidx,q,nphi):
    nodes,ws=gauss01(q);s,t=np.meshgrid(nodes,nodes,indexing='ij');ww=np.outer(ws,ws)
    ans=0j
    for rv in [rlo[cidx],rhi[cidx]]:
        ur=rv-ri
        for zv in [zlo[cidx],zhi[cidx]]:
            uz=zv-zi
            for rf,zf in [(s,s*t),(s*t,s)]:
                rp=(ri+ur*rf).ravel();zp=(zi+uz*zf).ravel()
                wt=(abs(ur*uz)*s*ww).ravel()
                val=mode_kernel(ri,zi,rp,zp,nphi)
                ans+=np.dot(val, rp*wt*(rp/r[cidx])**2)
    return ans

def evaluation(obs_r,obs_z,obs_cell,ns=5,phi=72,duffy=7):
    srcnodes,srcweights=gauss01(ns)
    rp=rlo[:,None]+(rhi-rlo)[:,None]*srcnodes[None,:]
    zz=zlo[:,None]+(zhi-zlo)[:,None]*srcnodes[None,:]
    wr=(rhi-rlo)[:,None]*srcweights[None,:]
    wz=(zhi-zlo)[:,None]*srcweights[None,:]
    srcR=np.broadcast_to(rp[:,:,None],(nv,ns,ns))
    srcZ=np.broadcast_to(zz[:,None,:],(nv,ns,ns))
    srcW=wr[:,:,None]*wz[:,None,:]*srcR*(srcR/r[:,None,None])**2
    sr=srcR.ravel();sz=srcZ.ravel();sw=srcW.reshape(nv,ns,ns)
    out=np.empty(len(obs_r),complex)
    begin=time.monotonic()
    for i,(ri,zi,idx) in enumerate(zip(obs_r,obs_z,obs_cell)):
        vals=mode_kernel(ri,zi,sr,sz,phi).reshape(nv,ns,ns)
        row=np.sum(vals*sw,axis=(1,2))
        row[idx]=self_weighted(ri,zi,idx,duffy,phi)
        ein=1j*jv(1,K*DX*ri)*np.exp(1j*K*DZ*zi)
        # On each cell, Psharp/chi is p[idx]/chi(rcenter), not p[idx]/chi(robs).
        out[i]=ein+np.dot(row,p)-p[idx]/chi[idx]
        if (i+1)%80==0:
            print('diagnostic observations',i+1,'/',len(obs_r),'elapsed',round(time.monotonic()-begin,1),flush=True)
    return out

def main():
    begin=time.monotonic()
    # independent Gauss points in each cell (not original collocation centers)
    nodes,weights=gauss01(2)
    rr=[];zz=[];inds=[];vwt=[]
    for ci in range(nv):
        for ir in range(2):
            for iz in range(2):
                ro=rlo[ci]+(rhi[ci]-rlo[ci])*nodes[ir]
                zo=zlo[ci]+(zhi[ci]-zlo[ci])*nodes[iz]
                rr.append(ro);zz.append(zo);inds.append(ci)
                w=(BETA/DELTA)*(ro/A)**2
                vwt.append(2*np.pi*ro*(rhi[ci]-rlo[ci])*(zhi[ci]-zlo[ci])*weights[ir]*weights[iz]*w)
    rr=np.array(rr);zz=np.array(zz);inds=np.array(inds,dtype=int);vwt=np.array(vwt)
    rho=evaluation(rr,zz,inds)
    eta=float(np.sqrt(np.sum(vwt*abs(rho)**2)/C))
    data={ 'scope':'R65 axis lift of stored 80-cell m0 coefficients only',
           'quadrature_type':'2x2 target weighted Gauss, 5x5 source Gauss, 72 phi midpoint, 7x7 Duffy',
           'observations':len(rr),'weighted_2x2_gauss_residual_diagnostic_V_m':eta,
           'max_pointwise_sample_residual_V_m':float(np.max(abs(rho))),
           'min_pointwise_sample_residual_V_m':float(np.min(abs(rho))),
           'maxwell_equation':'exact toroidal m0 outgoing integral equation; noncertified numerical quadrature',
           'interval_certified':False,
           'elapsed_seconds':time.monotonic()-begin }
    (ROOT/'R66_LIFT_INDEPENDENT_QUADRATURE.json').write_text(json.dumps(data,indent=2)+'\n')
    np.savez_compressed(ROOT/'R66_LIFT_DIAGNOSTIC_SAMPLES.npz',sample_r=rr,sample_z=zz,cell=inds,weights=vwt,constitutive_residual=rho)
    print(json.dumps(data,indent=2))
if __name__=='__main__':main()
