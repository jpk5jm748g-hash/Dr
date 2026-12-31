"""Whole interval of the static recoil 0.05..0.0581 (20 to 80 C). On each sub-interval the matrix P is interpolated linearly between the two nodes.
The inequality is tested in exact arithmetic at both ends and in the middle with a margin of twice the second difference of the matrix inequality.
Temperature range 20 to 80 C: the controller of the reference temperature is tested with the scaled recoil and conductivity.
Based on wide_orbit_cert.py. Exact certificate for the ten-tonne N42 magnet on a wide synchronous orbit.
Blocks (per unit of the change dB of the applied field in body axes; chi = static susceptibility bound, sigma = conductivity):
 recoil  |dM - chi dB/mu0| <= (chi/mu0) (|dB|_V + sqrt(7/4) |dB|_E)/(1-2chi)     E = enclosing ball
 eddy    |J| <= sigma d/dt( |A|_V,min gauge + cP * chi (|dB|_V + sqrt(7/4)|dB|_E)/(1-2chi) ),  cP = 0.4273 V^(1/3) (Sobolev)
Checked in rational arithmetic: P > 0 and
 Ac'P + P Ac + W1 + lam W2 + P (N1 + N2/lam) P < 0        (all matrices rounded to 1e-12)
usage: wide_orbit_cert.py LA DA HA
"""
import sys,json,numpy as np
EPS=1e-6
from fractions import Fraction as F
import wide_orbit as w
from scipy.linalg import solve_continuous_are as care,eigvals
def fields(o,X,e=.02):
    q0=np.array([0,o.d,-o.h]);be=w.M*o.Om**2*o.l/(w.Br/w.mu0*w.M/w.rho)
    def B(y):
        R=w.rot(y[3:]);f=[g@R for g in w.basis(X@R.T+q0+o.l*y[:3])];return o.al*f[0]+o.b*f[1]
    T=[]
    for j in range(5):
        v=lambda m:B(m*e*np.eye(5)[j]);T.append((45*(v(1)-v(-1))-9*(v(2)-v(-2))+(v(3)-v(-3)))/60/e)
    return T+[be*w.basis(X+q0)[2]]
def ball(R,n=8):
    x,wx=np.polynomial.legendre.leggauss(n);r=R*(x+1)/2;ph=2*np.pi*np.arange(2*n)/(2*n)
    P=[(ri*np.sqrt(1-c*c)*np.cos(t),ri*np.sqrt(1-c*c)*np.sin(t),ri*c) for ri in r for c in x for t in ph]
    W=[wi*R/2*ri*ri*wc*np.pi/n for ri,wi in zip(r,wx) for wc in wx for t in ph];return np.array(P),np.array(W)
def forms(LA,DA,HA,chi_static,chi=.05,n=(6,20,6),th=2.,ph=.15):
    o=w.Orbit(LA,DA,HA,chi=chi_static,n=n);assert o.ok
    X,W=w.quad(o.a,o.L,n);T=fields(o,X);NV=np.array([[(W[:,None]*p*q).sum() for q in T] for p in T])
    R=np.hypot(o.a,o.L/2);X,W=ball(R);T=fields(o,X);NE=np.array([[(W[:,None]*p*q).sum() for q in T] for p in T])
    S=((1+th)*NV+(1+1/th)*1.75*NE)/(1-2*chi)**2      # >= (|dB|_V+sqrt(7/4)|dB|_E)^2/(1-2chi)^2
    c=chi/w.mu0/o.U;cP=.4273*(w.M/w.rho)**(1/3)
    W2=(1+ph)*o.D+(1+1/ph)*w.sig*o.Om/o.U*cP**2*chi**2*S
    ratio=float(np.sqrt(max(np.linalg.eigvals(np.linalg.solve(NV[:5,:5],S[:5,:5])).real)))
    return o,c*NV[:5,:5],c*S,o.D[:5,:5],W2,ratio
def closed(o,K,W1,W2):
    A,B=o.system()[:2];Ac=A-B@K;s=np.zeros((6,11));s[:5,:5]=np.eye(5);s[5,10]=1;t=np.zeros((6,11));t[:5,5:10]=np.eye(5);t[5]=-K[0]
    return Ac,s.T@W1@s,t.T@W2@t
def ric(o,N1,W1,N2,W2,gam,lam):
    A,B=o.system()[:2];s=np.zeros((6,11));s[:5,:5]=np.eye(5);s[5,10]=1;t=np.zeros((6,11));t[:5,5:10]=np.eye(5);u=np.zeros((6,1));u[5]=1
    E=np.zeros((11,10));E[5:10,:5]=w.sqrtm(N1);E[5:10,5:]=w.sqrtm(N2)/np.sqrt(lam)
    Q=s.T@W1@s+lam*t.T@W2@t+1e-7*np.eye(11);r=lam*W2[5,5]+1e-8;S=lam*t.T@W2@u
    try:P=care(A,np.hstack([B,E]),Q,np.diag([r]+[-gam**2]*10),s=np.hstack([S,np.zeros((11,10))]))
    except Exception:return None
    P=(P+P.T)/2
    if np.linalg.eigvalsh(P).min()<=0:return None
    K=(B.T@P+S.T)/r
    return None if eigvals(A-B@K).real.max()>=0 else (K,P)
def rat(X,k=12):return [[F(round(float(v)*10**k),10**k) for v in r] for r in np.atleast_2d(X)]
def mul(A,B):
    Bt=list(zip(*B));return [[sum(x*y for x,y in zip(r,c)) for c in Bt] for r in A]
def posdef(S):
    S=[list(r) for r in S];n=len(S);m=[]
    for i in range(n):
        p=S[i][i]
        if p<=0:return False,None
        m.append(p)
        for j in range(i+1,n):
            f=S[j][i]/p
            for k in range(i,n):S[j][k]-=f*S[i][k]
    return True,float(min(m))
def exact(Ac,Q1,Q2,N1,N2,P,lam,c=0.):
    n=11;sym=lambda M:(M+M.T)/2;L=F(round(lam*10**6),10**6);Pp=rat(sym(P));A=rat(Ac);q1=rat(sym(Q1));q2=rat(sym(Q2));a=rat(sym(N1));b=rat(sym(N2))
    N=[[F(0)]*n for _ in range(n)]
    for i in range(5):
        for j in range(5):N[5+i][5+j]=a[i][j]+b[i][j]/L
    PA=mul(Pp,A);PNP=mul(mul(Pp,N),Pp);X=[[-(PA[i][j]+PA[j][i]+q1[i][j]+L*q2[i][j]+PNP[i][j]) for j in range(n)] for i in range(n)]
    cc=F(round(c*10**12)+(c>0),10**12)
    for i in range(n):X[i][i]-=cc
    return posdef(Pp),posdef(X)
if __name__=='__main__':
    la,da,ha=map(float,sys.argv[1:4]);o,N1,W1,N2,W2,rt=forms(la,da,ha,.05);best=(1e9,None)
    for lam in 10.**np.arange(-3,3.01,.25):
        if ric(o,N1,W1,N2,W2,50.,lam) is None:continue
        lo,hi=1e-2,50.
        for _ in range(26):
            m=(lo*hi)**.5
            if ric(o,N1,W1,N2,W2,m,lam) is None:lo=m
            else:hi=m
        if hi<best[0]:best=(hi,lam)
    g,lam=best;print('GAIN',json.dumps(dict(shape=[la,da,ha],gamma=g,lam=lam,recoil_factor=rt)),flush=True)
    if g<1:
        gu=max(g*1.05,min(.97,g*1.15));K,P=ric(o,N1,W1,N2,W2,gu,lam);K=np.array([[float('%.6g'%v) for v in K[0]]])
        Ac,Q1,Q2=closed(o,K,W1,W2);P=P  # Riccati solution for gu<1 leaves slack at gamma=1
        def feas(o_,N1,W1,N2,W2):
            Ac,Q1,Q2=closed(o_,K,W1,W2);E=np.zeros((11,11));E[5:10,5:10]=N1+N2/lam;Q=Q1+lam*Q2+EPS*np.eye(11);out=None
            I=np.eye(11);H=np.block([[Ac,E],[-Q,-Ac.T]])          # bounded-real Riccati for fixed K
            v,V=np.linalg.eig(H);k=np.argsort(v.real)[:11]
            if np.abs(v.real).min()<1e-9:return None
            P=np.real(V[11:,k]@np.linalg.inv(V[:11,k]));P=(P+P.T)/2
            global PLAST;PLAST=P
            return exact(Ac,Q1,Q2,N1,N2,P,lam),float(-eigvals(Ac).real.max()),float(np.linalg.eigvalsh(P).min())
        w.sig*=1.162                                          # 1/b^2 at 80 C, b=0.928; susceptibility 0.05/b^2=0.0581
        L0=lam
        m=int(sys.argv[4]) if len(sys.argv)>4 else 4;G=np.linspace(.05,.0581,2*m+1);DAT=[forms(la,da,ha,float(c),chi=.0581)[:5] for c in G]
        def Xf(d,P):
            Ac,Q1,Q2=closed(d[0],K,d[2],d[4]);N=np.zeros((11,11));N[5:10,5:10]=d[1]+d[3]/lam;return -(P@Ac+Ac.T@P+Q1+lam*Q2+P@N@P)
        def solve(k,lam_,eps):                                 # certificate matrix at the node k for the common lam and eps
            global EPS,lam
            EPS,lam=eps,lam_;r=feas(*DAT[k]);return PLAST if r else None
        setting=None
        for eps in (1e-1,3e-2,1e-2,3e-3,1e-3,3e-4,1e-4,3e-5,1e-5,3e-6,1e-6):   # largest slack that is available at all nodes tested
            for f_ in (1.,.9,1.1,.8,1.2,.7,1.35):
                l_=round(L0*f_,4)
                if all((lambda P:P is not None and np.linalg.eigvalsh(P).min()>0)(solve(k,l_,eps)) for k in (0,m,2*m)):setting=(eps,l_);break
            if setting:break
        print('SETTING',json.dumps(setting),flush=True)
        if setting is None:sys.exit(0)
        eps,lam_=setting;NP=[solve(2*j,lam_,eps) for j in range(m+1)];lam=lam_;nok=0;worst=1e9
        for j in range(m):
            if NP[j] is None or NP[j+1] is None:print('RANGE',json.dumps(dict(interval=[float(G[2*j]),float(G[2*j+2])],ok=False,why='no node matrix')),flush=True);continue
            Ps=[NP[j],(NP[j]+NP[j+1])/2,NP[j+1]];Xs=[Xf(DAT[2*j+i],Ps[i]) for i in range(3)];c=float(np.linalg.norm(Xs[0]+Xs[2]-2*Xs[1],2))
            me=[float(np.linalg.eigvalsh((x+x.T)/2).min()) for x in Xs];ok=False;pv=None
            if min(me)>2*c:
                res=[]
                for i in range(3):
                    d=DAT[2*j+i];Ac,Q1,Q2=closed(d[0],K,d[2],d[4]);res.append(exact(Ac,Q1,Q2,d[1],d[3],Ps[i],lam,2*c))
                ok=all(x[0][0] and x[1][0] for x in res);pv=[x[1][1] for x in res]
            nok+=ok;worst=min(worst,min(me)/(2*c))
            print('RANGE',json.dumps(dict(interval=[float(G[2*j]),float(G[2*j+2])],ok=ok,second_difference=c,min_eig=me,dP=float(np.linalg.norm(NP[j+1]-NP[j],2)/np.linalg.norm(NP[j],2)),pivots=pv)),flush=True)
        print('RESULT',json.dumps(dict(intervals=m,ok=nok,eps=eps,lam=lam,smallest_ratio=worst)),flush=True)
        print('ORBITS',json.dumps([dict(cs=float(c),b=d[0].b,alpha=d[0].al,Omega=d[0].Om,residual=max(map(abs,d[0].res))) for c,d in zip(G,DAT)]))
