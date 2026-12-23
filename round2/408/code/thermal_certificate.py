"""R2 frozen collocation residual-to-error certificate and finite-line bound.
The actual discrete kernel coefficients are frozen as binary64 inputs, so this
certifies the exact linear system with those entries, not exp1 evaluation error
or the continuous-in-time solution. No error cancellation is assumed.
"""
from pathlib import Path
import csv,math
import numpy as np
from continuous import iv,add,mul,sub,div,isum,hi,lo
import study as s
D=Path(__file__).resolve().parent.parent/'data'
def upper_sum(v):return isum(iv(np.asarray(v,dtype=float)))[1] if len(v) else 0.
def certify(m,mode):
    q,r,dp,ph,pw,re,rev,film,wall,G,dg,res=s.response(2000,float(m),mode)
    nt,nx,n=q.shape;dz=s.ELL/nx;b=dz/((m/s.N)*s.CP);ra=b/(-np.expm1(-b/r));assert np.all(dg>=0)
    # Strict row diagonal dominance for B = ra I + D_1.
    diag=add(iv(ra),iv(np.diag(dg[0])));off=dg[0].copy();np.fill_diagonal(off,0)
    beta=float(np.min(sub(diag,isum(iv(off),axis=1))[0]));assert beta>0
    dn=isum(iv(dg),axis=2)[1].max(axis=1)
    eps=np.zeros((nt,nx));e=np.zeros_like(eps)
    for i in range(nt):
        for j in range(nx):
            now=add(mul(iv(ra),iv(q[i,j])),isum(mul(iv(dg[0]),iv(q[i,j][None,:])),axis=1))
            if j:now=add(now,mul(iv(b),isum(iv(q[i,:j]),axis=0)))
            if i:
                # For each target lateral, sum all history products at that axial cell.
                d=dg[1:i+1][::-1];p=mul(iv(d),iv(q[:i,j,None,:]));p=tuple(a.transpose(1,0,2).reshape(n,-1) for a in p);now=add(now,isum(p,axis=1))
            rr=sub(now,iv(1));eps[i,j]=max(abs(rr[0]).max(),abs(rr[1]).max())
            a=hi(b*upper_sum(e[i,:j]));mem=upper_sum(hi(dn[1:i+1][::-1]*e[:i,j]));e[i,j]=hi(hi(hi(eps[i,j]+a)+mem)/beta)
    # Heat rate error at any return setpoint in the 30--70 C interval.
    dmax=hi((288.15+60)-303.15);heat_err=hi(hi(hi(dmax*dz)*n)*isum(iv(e),axis=1)[1].max())
    # Finite line vs infinite line for prescribed piecewise axial loads; relative error of axial mean deficit.
    ratio=float(np.max(q.max(axis=1)/q.mean(axis=1)));alpha=2.7/2.4e6;diffusion=math.sqrt(4*alpha*30*s.YEAR);uniform=diffusion/(s.ELL*math.sqrt(math.pi));general=min(1,ratio*uniform)
    return dict(mode=mode,flow_kg_s=m,diag_margin=beta,residual_upper=float(eps.max()),solution_error_upper=float(e.max()),heat_error_upper_W=float(heat_err),diffusion_length_m=diffusion,uniform_axial_mean_relative_bound=uniform,max_axial_load_ratio=ratio,prescribed_load_mean_relative_bound=general)
def main():
    rows=[]
    for mode in s.MODES:
        for m in [10,14]:
            row=certify(m,mode);rows.append(row);print(row,flush=True)
    with open(D/'thermal_certificates.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
