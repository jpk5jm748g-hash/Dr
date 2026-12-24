"""Independent floating point checks: (1) coefficients recomputed state by state by direct inversion, (2) the nonlinear
inequality sqrt(sum w*ell^2) >= N - C N^2 tested on random and adversarial displacements."""
import sys,json,numpy as np
from geom import *
va,vb,phi,th=map(float,sys.argv[1:5]);HB,HS,HD,HC=full(va,vb,phi,th);rng=np.random.default_rng(1);wS=va/LS;wL=vb/(LC/2)**3
bB=np.array([np.array(d)/L@h for (_,_,d,L),h in zip(bars,HB)]);bS=np.array([np.array(d)/np.sqrt(l)@h for (_,_,d,l),h in zip(segs,HS)])
def parts(D):
    keep=[i for i in range(48) if i not in D];K=(bB[keep].T*th/LB[keep])@bB[keep]+(bS.T*wS)@bS;K[range(81,105),range(81,105)]+=phi
    for w,h,p in zip(wL,HD,PR):K+=w*h.T@p@h
    return keep,K
def stack(z,keep):
    e=phi*(z[81:]@z[81:])
    for i in keep:
        d=np.array(bars[i][2],float);e+=th*(np.linalg.norm(d+HB[i]@z)-LB[i])**2/LB[i]
    for i in range(48):
        d=np.array(segs[i][2],float);e+=wS[i]*(np.linalg.norm(d+HS[i]@z)-LS[i])**2
    for i in range(24):
        c=np.array(lines[i][3],float)+HC[i]@z;y=HD[i]@z;t=c/np.linalg.norm(c);e+=wL[i]*(y@y-(y@t)**2)
    return e**.5
R=float(sys.argv[5]);C=float(sys.argv[6]);worst=9;gm=0;n=0
g=np.zeros(105);g[2:81:3]=[float(x)*9.81 for x in masses(Q(1,4),Q(30))]
for D in STATES:
    keep,K=parts(D);X=np.linalg.inv(K);gm=max(gm,(g@X@g)**.5)
    if D and rng.random()<.8:continue
    w,V=np.linalg.eigh(K);cand=[V[:,j]/w[j]**.5 for j in range(12)]+[-V[:,j]/w[j]**.5 for j in range(12)]
    for _ in range(12):
        a=rng.normal(size=105);cand.append(V@(a/w**.5)/np.linalg.norm(a));a[8:]=0;cand.append(V@(a/w**.5)/np.linalg.norm(a))
    for c in cand:
        worst=min(worst,stack(R*c,keep)-(R-C*R*R));n+=1
print('direct G (b=250, 30 t)',gm,'| nonlinear samples',n,'min margin (m^1/2)',worst);assert worst>0
