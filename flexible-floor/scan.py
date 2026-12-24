"""Floating point search for beam data that pass. Not a proof."""
import numpy as np,sys
from model import *
bars,segs,lines=geometry()
def H(u,l):
    M=np.zeros((3,81))
    if u is not None:M[:,3*u:3*u+3]+=np.eye(3)
    if l is not None:M[:,3*l:3*l+3]-=np.eye(3)
    return M
HB=[H(u,l) for u,l,_,_ in bars];HS=[H(u,l) for u,l,_,_ in segs]
bB=np.array([np.array(d)/L@h for (_,_,d,L),h in zip(bars,HB)]);LB=np.array([L for *_,L in bars],float)
LS=np.sqrt([l for *_,l in segs]);bS=np.array([np.array(d)/np.sqrt(l)@h for (_,_,d,l),h in zip(segs,HS)])
HD=[];HC=[];PR=[];LC=np.sqrt([l for *_,l in lines])
for a,m,b,d,l in lines:
    M=np.zeros((3,81));M[:,3*m:3*m+3]=np.eye(3)
    for q in(a,b):M[:,3*q:3*q+3]-=np.eye(3)/2
    HD.append(M);HC.append(H(b,a));t=np.array(d)/np.sqrt(l);PR.append(np.eye(3)-np.outer(t,t))
def run(b,tau,other,va,vb,verbose=False):
    """va: EA_eff/k, vb: 6EI_eff/k (m^2) ; weights va/len, vb/len^3"""
    ba=b-.0002*tau;k=190e6*ba*ba;m=np.array([float(x) for x in masses(Q(b).limit_denominator(1000),Q(other))]);M=m.sum()
    wS=va/LS;wL=vb/(LC/2)**3
    K=(bB.T/LB)@bB+(bS.T*wS)@bS
    for w,h,p in zip(wL,HD,PR):K+=w*h.T@p@h
    g=np.zeros(81);g[2::3]=m*9.81
    F=np.vstack(HB+HS+HD+HC+[g[None]]);X=np.linalg.inv(K);Y=F@X;diag=np.einsum('ij,ij->i',Y,F);p=Y@bB.T;S0=bB@X@bB.T
    out=[]
    for D in STATES:
        v=diag.copy()
        if D:
            i=list(D);S=np.diag(LB[i])-S0[np.ix_(i,i)]
            if np.linalg.eigvalsh(S)[0]<=1e-9:return None
            v+=np.einsum('ij,jk,ik->i',p[:,i],np.linalg.inv(S),p[:,i])
        G=np.sqrt(v[-1]);t=np.sqrt(v[:-1].reshape(-1,3).sum(1));aB,aS,aD,aC=t[:48],t[48:96],t[96:120],t[120:]
        out.append((D,G,aB,aS,aD,aC))
    s=3**.5*250/210e3;U=.5*k*s*s
    db=0
    for L in(3,5):
        ep=s/L**.5;h=9*ba*ba/(12*L*L)-ep
        if h<=0:return None
        db+=24*210e6*b*b*ep**2*(5*.0005**2/L)/(2*h)
    dem=2.1+db+M*.6/8;worst=None
    for D,G,aB,aS,aD,aC in out:
        R=s
        for _ in range(60):
            keep=[i for i in range(48) if i not in D]
            if (aB[keep]*R>1.5).any() or (aS*R>2).any():R=np.inf;break
            c=np.sqrt(((aB**2/(2*(LB-aB*R)))[keep]**2/LB[keep]).sum()+(wS*(aS**2/(2*(LS-aS*R)))**2).sum()+(wL*(aD*aC/LC)**2).sum())
            if 4*c*s>=1:R=np.inf;break
            Rn=(1-np.sqrt(1-4*c*s))/(2*c)
            if abs(Rn-R)<1e-12:break
            R=Rn
        sl=U-dem-G*R
        if worst is None or sl<worst[0]:worst=(sl,D,G,R,c,aS.max(),aD.max())
    # section implied: secant stiffness -> plastic data
    d=s*np.sqrt(k/(k*vb/64));
    return dict(slack=worst[0],D=worst[1],G=worst[2],R=worst[3],C=worst[4],U=U,dem=dem,Delta4=d,Pcap=U/d,ka=va*k,kb=vb*k/64)
if __name__=='__main__':
    for b in(.25,.3):
        for va in(.02,.05,.1,.2):
            for vb in(.02,.05,.1,.2,.5):
                r=run(b,20,20,va,vb);print(b,va,vb,None if r is None else {k:(round(float(x),5) if k!='D' else x) for k,x in r.items()},flush=True)
