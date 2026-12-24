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
def full(va,vb,phi,th):
    """105 coordinates: 27 floor nodes and 8 base points"""
    ext=lambda M:np.hstack([M,np.zeros((3,24))]);hb=[]
    for (u,l,d,L),h in zip(bars,HB):
        m=ext(h)
        if l is None:
            i=P.index((P[u%9][0]-d[0],P[u%9][1]-d[1]));m[:,81+3*i:84+3*i]-=np.eye(3)
        hb.append(m)
    return hb,[ext(h) for h in HS],[ext(h) for h in HD],[ext(h) for h in HC]
