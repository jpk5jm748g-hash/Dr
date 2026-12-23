"""A posteriori algebraic bound for the frozen finite-line quadrature matrices."""
from pathlib import Path
import csv
import numpy as np
import study as s
from r3_thermal import finite_kernel,solve,power
from continuous import iv,isum,hi,lo,add,mul,div
D=Path(__file__).resolve().parent.parent/'data'
def main():
    K=finite_kernel(120,8,32);np.save(D/'r3_finite_kernel.npy',K);rows=[];nt,n,_=K.shape;nx=n//s.N;m=14.;x=331.2087768554687
    for mode in ('smooth','combined'):
        q,res,ph,pw,ra,b=solve(m,mode,K);q=q.reshape(nt,n);B=ra*np.eye(n)+K[0]+np.kron(np.tril(np.ones((nx,nx)),-1),b*np.eye(s.N));M=np.linalg.inv(B)
        # Freeze B exactly (binary64). Norm of exact I-MB enclosed by interval products and sums.
        prod=mul(iv(M[:,:,None]),iv(B[None,:,:]));p=isum(prod,axis=1);E=add(iv(np.eye(n)),(-p[1],-p[0]));theta=float(isum(iv(np.maximum(abs(E[0]),abs(E[1]))),axis=1)[1].max());assert theta<1
        im=float(isum(iv(abs(M)),axis=1)[1].max());beta=float(div(iv(im),(lo(1-theta),hi(1-theta)))[1]);d=isum(iv(abs(K)),axis=2)[1].max(axis=1)
        e=[];residuals=[]
        for i in range(nt):
            p=isum(mul(iv(B),iv(q[i][None,:])),axis=1)
            if i:
                kk=K[1:i+1][::-1];pp=mul(iv(kk),iv(q[:i,None,:]));pp=tuple(v.transpose(1,0,2).reshape(n,-1) for v in pp);p=add(p,isum(pp,axis=1))
            r=add(p,iv(-1.));rr=float(max(abs(r[0]).max(),abs(r[1]).max()));residuals.append(rr)
            hist=float(isum(mul(iv(d[1:i+1][::-1]),iv(np.array(e))),axis=0)[1]) if i else 0.
            e.append(float(mul(iv(beta),add(iv(rr),iv(hist)))[1]))
        err=float(mul(iv(max(e)),mul(iv(250*n),iv(348.15-x)))[1]);lip=0.
        for c in s.cycles(2,32):
            g=s.ETA_G*c['wt']-c['wp']/s.ETA_M+s.FAN*(c['qin']-c['qout']);lip=max(lip,abs(g/c['qin']-s.FAN),np.max(abs(g/c['denom']-s.FAN)))
        # Lipschitz constant rounded upward by a deliberately loose factor; report algebraic heat error as primary certificate.
        rows.append(dict(mode=mode,inverse_residual=theta,inverse_norm_upper=beta,residual_upper=max(residuals),q_error_upper=max(e),heat_error_upper_W=err,net_lipschitz_estimate=lip,net_error_estimate_W=err*lip));print(rows[-1],flush=True)
    with open(D/'r3_finite_certificate.csv','w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
