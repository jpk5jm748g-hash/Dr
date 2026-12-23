"""Enclose the true residual of an explicit piecewise-constant trial in the
finite 3D MATCHED Gaussian continuum, not the offset-line or actual wall model.
Positive quadrature, axial probability bounds, and outward arithmetic. The
large error is deliberately reported, not substituted for physical calibration.
"""
import os,json,sys
from pathlib import Path
import numpy as np
from mpmath import iv as I
import study as s
from continuous import lo,hi,iv,add,sub,mul,div,isum
I.dps=40
D=Path(__file__).resolve().parent.parent/'data'
M=lambda a:I.mpf(float(a))

def erf_bounds(x):
    # For |x|<=3.5, 65-term alternating Taylor series; term 65 bounds remainder.
    # <400 normal-range operations/term path, absolute term sum < 3.5*exp(12.25).
    # 2e-6 margin dominates truncation, binary64 rounding and Mills tail for |x|>3.5.
    y=np.minimum(abs(x),3.5); a=y.copy(); z=y.copy(); y2=y*y
    for n in range(1,65):
        a=-a*y2/n; z+=a/(2*n+1)
    z=np.copysign(1.1283791670955126*z,x)
    z=np.where(abs(x)>3.5,np.copysign(1.,x),z)
    return np.maximum(-1.,lo(z-2e-6)),np.minimum(1.,hi(z+2e-6))

def pref(v):
    # 1e-11 dominates gamma_n for n<4000; v>=0. Exact stored bin bounds.
    assert len(v)<4000 and np.min(v)>=0
    a=np.concatenate([np.zeros_like(v[:1]),np.cumsum(v,axis=0)],axis=0)
    return np.maximum(0,lo(a*(1-1e-11))),hi(a*(1+1e-11))

def kernel(nt,nx,ts,zs,alpha,k,sigma):
    dt=s.YEAR*30/nt/ts; dz=s.ELL/nx; step=dz/zs
    # All uniform endpoints exact for chosen powers of two. First step split at dyadic ages.
    age=np.r_[0.,dt*2.**np.arange(-22,0),np.arange(1,nt*ts+1)*dt]
    start,end=age[:-1],age[1:]; idx=np.r_[0,np.arange(23,len(age))].astype(int)
    assert len(idx)==nt*ts+1 and np.all(age[idx]==np.arange(nt*ts+1)*dt)
    z0=np.arange(nx*zs)*step; z1=z0+step; a0=np.arange(nx)*dz; a1=a0+dz
    # Bounds for the axial probability as a function of all z in target cell and age in bin.
    def argument(v):
        num=(v[None,None,:]-z1[None,:,None],v[None,None,:]-z0[None,:,None]);
        den=(lo(np.sqrt(lo(4*alpha*start[1:])))[:,None,None],hi(np.sqrt(hi(4*alpha*end[1:])))[:,None,None]);
        # alpha is frozen binary64; roundoff in multiply by 4 exact, one product and sqrt.
        return div(num,den)
    alo,ahi=argument(a0); blo,bhi=argument(a1)
    wlo=np.maximum(0.,lo(.5*lo(erf_bounds(blo)[0]-erf_bounds(ahi)[1]))); whi=np.minimum(1.,hi(.5*hi(erf_bounds(bhi)[1]-erf_bounds(alo)[0])))
    wlo=np.concatenate([np.zeros_like(wlo[:1]),wlo]);whi=np.concatenate([np.ones_like(whi[:1]),whi]);
    # Exact radial age integral for self; monotone exp factor bounds for cross terms.
    rl=[];ru=[]
    for a,b in zip(start,end):
        A=M(sigma)**2+M(alpha)*M(a); B=M(sigma)**2+M(alpha)*M(b); z=I.log(B/A)/(4*I.pi*M(k));
        low=[];high=[]
        for d in (0,100,200,300):
            low.append(max(0.,float(lo(float((z*I.exp(-d*d/(4*A))).a)))));high.append(float(hi(float((z*I.exp(-d*d/(4*B))).b))))
        rl.append(low);ru.append(high)
    lower=np.maximum(0.,lo(wlo[:,:,:,None]*np.array(rl)[:,None,None,:])); upper=hi(whi[:,:,:,None]*np.array(ru)[:,None,None,:]);
    # Prefix bounds of exact sums of lower-bin/upper-bin values separately.
    Llo,Lhi=pref(lower); Ulo,Uhi=pref(upper)
    return tuple(x[idx] for x in (Llo,Lhi,Ulo,Uhi))

def main(ts=8,zs=4):
    nt,nx,N=120,8,4; dz=s.ELL/nx; k=2.7; cv=2.4e6; alpha=k/cv; sigma=.0834; m=14.; x=331.2087768554687
    q,r,*_=s.response(2000,m,'combined',steps=nt,axial=nx); c=m/N*s.CP; d=348.15-x
    assert q.shape==(nt,nx,N) and q.min()>0
    Llo,Lhi,Ulo,Uhi=kernel(nt,nx,ts,zs,alpha,k,sigma)
    print('kernel complete',ts,zs,flush=True)
    # Exact piecewise-linear axial transport bounds at every subcell endpoint.
    z=np.arange(nx*zs); cell=z//zs; zf=z%zs; f0=zf*dz/zs; f1=(zf+1)*dz/zs
    pre=np.concatenate([np.zeros_like(q[:,:1,:]),np.cumsum(q,axis=1)],axis=1)[:,cell,:]
    v0=lo((lo(pre*(1-1e-12))*dz+lo(q[:,cell,:]*f0[None,:,None]))/c*(1-1e-12)); v1=hi((hi(pre*(1+1e-12))*dz+hi(q[:,cell,:]*f1[None,:,None]))/c*(1+1e-12))
    rq=mul(iv(r),iv(q[:,cell,:])); base=sub(sub(iv(1.),rq),(v0,v1)); sq=0.; maxr=0.; lowall=1e100;hiall=-1e100
    # Telescoping time convolution: q0 F(t) minus nonnegative load drops.
    # The stored piecewise constant trial decreases componentwise in time.
    dist=abs(np.arange(N)[:,None]-np.arange(N)[None,:]); lag=np.arange(nt)
    drop=q[:-1]-q[1:]; assert np.min(drop)>0 and np.all(q[:-1]<=2*q[1:]) # Sterbenz exact
    for j in range(ts):
        A=np.take(Llo[lag*ts+j],dist,axis=-1); B=np.take(Uhi[lag*ts+j+1],dist,axis=-1)
        for n in range(nt):
            poslo=lo(np.einsum('tjab,jb->ta',A[n],q[0])*(1-1e-11)); poshi=hi(np.einsum('tjab,jb->ta',B[n],q[0])*(1+1e-11))
            neglo=lo(np.einsum('ltjab,ljb->ta',A[:n],drop[n-1::-1])*(1-1e-11)) if n else 0.
            neghi=hi(np.einsum('ltjab,ljb->ta',B[:n],drop[n-1::-1])*(1+1e-11)) if n else 0.
            Hlo=np.maximum(0.,lo(poslo-neghi)); Hhi=hi(poshi-neglo)
            Rlo=lo(base[0][n]-Hhi); Rhi=hi(base[1][n]-Hlo); err=np.maximum(abs(Rlo),abs(Rhi)); maxr=max(maxr,float(err.max())); sq=hi(sq+float(hi(np.sum(err*err)*(1+1e-11)))); lowall=min(lowall,float(Rlo.min()));hiall=max(hiall,float(Rhi.max()))
    rms=float(hi(np.sqrt(hi(sq/(nt*ts*nx*zs*N)))));Qhat=float(q.sum(axis=(1,2)).mean()*dz*d)
    # Certified error in mean heat via axial coercivity: ||J e||²/(2c) <= ||R||²/(4r).
    # All constants and trial entries frozen; conservative 1e-10 cushion for scalar operations.
    errQ=float(hi(N*np.sqrt(s.ELL*c/(2*r))*rms*d*(1+1e-10))); standard=float(hi(N*s.ELL*rms*d/r*(1+1e-10)))
    result=dict(model='finite matched Gaussian, unbounded homogeneous rock',nt=nt,nx=nx,time_sub=ts,axial_sub=zs,sigma_m=sigma,frozen_alpha=alpha,r=r,delta_K=d,trial_mean_heat_W=Qhat,residual_rms_upper_normalized=rms,residual_rms_upper_K=rms*d,residual_max_upper_normalized=maxr,residual_range=[lowall,hiall],standard_heat_error_W=standard,axial_coercivity_heat_error_W=errQ,heat_lower_W=float(lo(Qhat-errQ-1e-5)),heat_upper_W=float(hi(Qhat+errQ+1e-5)))
    (D/f'r4_continuum_{ts}_{zs}.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2),flush=True)
    np.save(D/'r4_continuum_trial.npy',q)
if __name__=='__main__':main(*(list(map(int,sys.argv[1:])) or [8,4]))
