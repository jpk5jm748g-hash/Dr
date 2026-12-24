"""Independent floating point checks: (1) coefficients recomputed state by state by direct inversion, (2) the nonlinear
inequality sqrt(sum w*ell^2) >= N - C N^2 tested on random and adversarial displacements."""
import sys,json,numpy as np
from scan import *
va,vb=float(sys.argv[1]),float(sys.argv[2]);rng=np.random.default_rng(1);wS=va/LS;wL=vb/(LC/2)**3
def parts(D):
    keep=[i for i in range(48) if i not in D];K=(bB[keep].T/LB[keep])@bB[keep]+(bS.T*wS)@bS
    for w,h,p in zip(wL,HD,PR):K+=w*h.T@p@h
    return keep,K
def stack(z,keep):
    e=0
    for i in keep:
        d=np.array(bars[i][2],float);e+=(np.linalg.norm(d+HB[i]@z)-LB[i])**2/LB[i]
    for i in range(48):
        d=np.array(segs[i][2],float);e+=wS[i]*(np.linalg.norm(d+HS[i]@z)-LS[i])**2
    for i in range(24):
        c=np.array(lines[i][3],float)+HC[i]@z;y=HD[i]@z;t=c/np.linalg.norm(c);e+=wL[i]*(y@y-(y@t)**2)
    return e**.5
R=float(sys.argv[3]);C=float(sys.argv[4]);worst=9;gm=0;n=0
g=np.zeros(81);g[2::3]=[float(x)*9.81 for x in masses(Q(1,4),Q(30))]
for D in STATES:
    keep,K=parts(D);X=np.linalg.inv(K);gm=max(gm,(g@X@g)**.5)
    if D and rng.random()<.8:continue
    w,V=np.linalg.eigh(K);cand=[V[:,j]/w[j]**.5 for j in range(12)]+[-V[:,j]/w[j]**.5 for j in range(12)]
    for _ in range(12):
        a=rng.normal(size=81);cand.append(V@(a/w**.5)/np.linalg.norm(a));a[8:]=0;cand.append(V@(a/w**.5)/np.linalg.norm(a))
    for c in cand:
        worst=min(worst,stack(R*c,keep)-(R-C*R*R));n+=1
print('direct G (b=250, 30 t)',gm,'| nonlinear samples',n,'min margin (m^1/2)',worst);assert worst>0
