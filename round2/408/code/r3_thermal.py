"""Finite axial-length homogeneous Gaussian kernel; quadrature convergence (not interval quadrature)."""
from pathlib import Path
import csv
import numpy as np
from scipy.special import erfc, roots_legendre
import study as s
D=Path(__file__).resolve().parent.parent/'data'
def finite_kernel(nt,nx,order,k=2.7,cv=2.4e6,spacing=100.):
    alpha=k/cv;dz=s.ELL/nx;dt=30*s.YEAR/nt
    r=np.abs(np.arange(s.N,dtype=float)[:,None]-np.arange(s.N)[None,:])*spacing;np.fill_diagonal(r,s.RB)
    z=np.abs(np.arange(nx)[:,None]-np.arange(nx)[None,:]);x=np.arange(nx+1)*dz
    nodes,weights=roots_legendre(order);result=[]
    for i in range(nt):
        l=max(i*dt,s.RB**2/(4*alpha*80));u=(i+1)*dt
        ends=np.linspace(np.log(l),np.log(u),int(np.ceil((np.log(u)-np.log(l))/.5))+1)
        age=np.exp(((ends[:-1]+ends[1:])/2)[:,None]+np.diff(ends)[:,None]/2*nodes).ravel();w=(np.diff(ends)[:,None]/2*weights).ravel()
        a=np.sqrt(4*alpha*age);v=x[None,:]/a[:,None]
        h=a[:,None]/(2*np.sqrt(np.pi))*np.exp(-v*v)-x[None,:]/2*erfc(v)
        W=np.empty((len(age),nx));W[:,0]=1+2*(h[:,1]-h[:,0])/dz
        if nx>1:W[:,1:]=(h[:,2:]+h[:,:-2]-2*h[:,1:-1])/dz
        W=np.maximum(W,0)[:,z]
        rad=np.exp(-r[None,:,:]**2/(4*alpha*age[:,None,None]))/(4*np.pi*k)
        result.append(np.einsum('t,tij,tab->iajb',w,W,rad).reshape(nx*s.N,nx*s.N))
    return np.array(result)
def solve(m,mode,K):
    nt,n,_=K.shape;nx=n//s.N;dz=s.ELL/nx
    r,dp,ph,pw,*_=s.hydraulics(2000,m,mode);b=dz/(m/s.N*s.CP);ra=b/-np.expm1(-b/r)
    B=ra*np.eye(n)+K[0]+np.kron(np.tril(np.ones((nx,nx)),-1),b*np.eye(s.N))
    inv=np.linalg.inv(B);q=np.zeros((nt,n));res=0.
    for i in range(nt):
        hist=np.einsum('ijk,ik->j',K[1:i+1][::-1],q[:i]) if i else np.zeros(n)
        q[i]=inv@(1-hist);res=max(res,np.max(abs(B@q[i]+hist-1)))
    assert np.min(q)>0
    return q.reshape(nt,nx,s.N),res,ph,pw,ra,b
def power(q,m,x,ph,pw):
    nt,nx,n=q.shape;A=q.sum(axis=(1,2))*s.ELL/nx;C=m*s.CP;H=A*(348.15-x)+ph;th=x+H/C
    menu=s.cycles(2,32);net=[];idle=-s.FAN*H-pw-s.FIX
    for c in menu:
        g=s.ETA_G*c['wt']-c['wp']/s.ETA_M+s.FAN*(c['qin']-c['qout'])
        flow=np.maximum(0,np.minimum(H/c['qin'],np.min(C*(th[:,None]-s.DTMIN-c['bt'])/c['denom'],axis=1)))
        net.append(idle+g*flow)
    return float(np.maximum(idle,np.max(net,axis=0)).mean()),float((H-ph).mean())
def main():
    rows=[];nt=120;nx=8;m=14.;x=331.2087768554687
    for order in (8,16,32):
        K=finite_kernel(nt,nx,order)
        for mode in ('smooth','combined'):
            q,res,ph,pw,ra,b=solve(m,mode,K);p,h=power(q,m,x,ph,pw);rows.append(dict(model='finite_3D',order=order,mode=mode,heat_W=h,net_W=p,minimum_q=float(q.min()),residual=res))
        print('finite',order,rows[-2:],flush=True)
    for mode in ('smooth','combined'):
        q,*_=s.response(2000,m,mode);_,_,ph,pw,*_=s.hydraulics(2000,m,mode);p,h=power(q,m,x,ph,pw);rows.append(dict(model='independent_slice',order=0,mode=mode,heat_W=h,net_W=p,minimum_q=float(q.min()),residual=0.))
    with open(D/'r3_finite.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
