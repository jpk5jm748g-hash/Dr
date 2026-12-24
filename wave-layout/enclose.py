"""Global upper bound of the annual energy of three devices with one common local controller (D,I), any positions.
Second-order enclosure of (Ye+z)^-1 f around the centre of each controller box and branch and bound over the whole controller range.
Evaluated in double precision; MARGIN (MWh) is added to every bound and is far above the accumulated rounding error."""
import numpy as np, heapq
from numba import njit
MARGIN=1e-6
@njit(cache=True)
def bound(D,I,hD,hI,om,Ye,f0,U0,K,wt,pmax,HG):
    nf=len(om); nd=3; park=-500.*nd; cap=(.92*125000-1880)*nd; Dlo=D-hD; Dhi=D+hD
    tot=0.; js=0.; gD=0.; gI=0.; jq=0.; jind=0.
    for t in range(nf):
        w=om[t]; z=complex(D,-w*I); A=Ye[t].copy()
        for i in range(nd): A[i,i]+=z
        M=np.linalg.inv(A); MT=M.T.copy(); vc=f0[t]@MT; wv=vc@MT; de=np.sqrt(hD*hD+w*w*hI*hI); m=np.linalg.norm(M,2); q=de*m
        mm=m/(1-q) if q<1 else 1e300; mm=min(mm,1/Dlo); nw=np.sqrt((np.abs(wv)**2).sum(1)); r=de*de*mm*nw
        a=(np.abs(vc)**2).sum()/72; c=(np.conj(wv)*vc).sum()/72; e=(np.abs(wv)**2).sum()/72; R=np.sqrt((r*r).sum()/72)
        # P = 1/2 D mean|v|^2 , v = vc - d w + rho, d=dD - i w dI
        Pc=.5*D*a; pD=.5*a-D*c.real; pI=D*w*c.imag
        top=np.sqrt(a)+de*np.sqrt(e); quad=.5*Dhi*de*de*e+.5*hD*(2*hD*abs(c.real)+2*w*hI*abs(c.imag))+.5*Dhi*(2*top*R+R*R)
        dev=abs(pD)*hD+abs(pI)*hI+quad; Pu=min(Pc+dev,pmax[t]); Pl=max(0.,Pc-dev)
        YT=Ye[t].T.copy(); Fg=vc*z; yw=wv@YT; KT=K[t].T.copy(); U=U0[t]-Fg@KT; dU=yw@KT; YK=YT@KT
        rl=0.; rh=0.; vl=min(2.25,1.44*w*w)
        for j in range(nd):
            ny=np.sqrt((np.abs(YT[:,j])**2).sum())
            for b in range(72):
                x=abs(vc[b,j]); s=de*abs(wv[b,j])+r[b]; lo=max(0.,x-s); hi=x+s
                rl=max(rl,.88*Dlo*lo*lo/250000,lo*lo/vl); rh=max(rh,.88*Dhi*hi*hi/250000,hi*hi/vl)
                x=abs(Fg[b,j]); s=de*abs(yw[b,j])+ny*r[b]; lo=max(0.,x-s); hi=x+s; rl=max(rl,lo*lo/1.44e12); rh=max(rh,hi*hi/1.44e12)
        for k in range(2*nd):
            ny=np.sqrt((np.abs(YK[:,k])**2).sum()); lim=1.44 if k%2==0 else .175**2
            for b in range(72):
                x=abs(U[b,k]); s=de*abs(dU[b,k])+ny*r[b]; lo=max(0.,x-s); hi=x+s; rl=max(rl,lo*lo/w/w/lim); rh=max(rh,hi*hi/w/w/lim)
        for h in range(5):
            W=wt[t,h]
            if W==0: continue
            a2=HG[h]**2/8
            if rl*a2>1+1e-9: tot+=W*park; continue
            ub=max(park,min(.8096*a2*Pu-1880*nd,cap))
            if rh*a2<=1-1e-9 and .8096*a2*Pl-1880*nd>=park:
                k=.8096*a2*W; js+=W*(-1880*nd)+k*Pc; gD+=k*pD; gI+=k*pI; jq+=k*quad; jind+=W*ub
            else: tot+=W*ub
    return tot+min(jind,js+abs(gD)*hD+abs(gI)*hI+jq)
def enclose(mod,lower,HG,parkw,tol=.02,lim=400000,stop=None):
    om=np.array([f['w'] for f in mod]); Ye=np.array([f['Ye'] for f in mod]); K=np.array([f['G']@f['C'] for f in mod]); U0=np.array([f['U0'] for f in mod]); f0=np.array([(f['U0']@f['C'])@f['Ye'].T for f in mod]); wt=np.array([f['wt'] for f in mod])
    pm=np.array([np.real(np.einsum('bi,ij,bj->',f0[t].conj(),np.linalg.inv(Ye[t].real),f0[t]))/8/72*(1+1e-9) for t in range(len(om))])
    B=lambda D,I,a,b:(bound(D,I,a,b,om,Ye,f0,U0,K,wt,pm,HG)+(-1500.)*parkw)*.00876+MARGIN
    D,I,a,b=525000.,1e6,475000.,1e6; q=[(-B(D,I,a,b),D,I,a,b)]; n=0
    while n<lim and -q[0][0]>max(lower+tol,stop if stop is not None else -1e9):
        u,D,I,a,b=heapq.heappop(q); n+=1
        if a/475000.>=b/1e6: ch=[(D-a/2,I,a/2,b),(D+a/2,I,a/2,b)]
        else: ch=[(D,I-b/2,a,b/2),(D,I+b/2,a,b/2)]
        for x in ch: heapq.heappush(q,(max(u,-B(*x)),)+x)
    return -q[0][0],n
