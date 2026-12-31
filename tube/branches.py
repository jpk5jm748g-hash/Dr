"""All steady flows without dependence on s that are linked with a second flow: search at low degree, transfer to degree N, pseudo-arclength in the flow rate.
usage: branches.py N phi [Q a b R]"""
import sys,time,numpy as np
from math import *
import curved as T
N,ph=int(sys.argv[1]),float(sys.argv[2]);p=[float(z) for z in sys.argv[3:7]] or [1/3600/64,.002,.0015,.12];Q,a,b,R=p;phi=radians(ph);t0=time.time()
def low(n,seed,sec):
    s=T.Tube(n,phi,Q,a,b,R).start();c=s.steady();E=c@s.K0@c;s.E=E;rng=np.random.default_rng(seed);lk=np.linalg.cholesky(s.K0);F=[c];t1=time.time();tr=0
    while time.time()-t1<sec:
        tr+=1;z=rng.standard_normal(len(c))*np.exp(-np.arange(len(c))/(10+20*rng.random()));z=np.linalg.solve(lk.T,z);amp=10**rng.uniform(-1,.8);d=c+z/sqrt(z@s.K0@z)*sqrt(E)*amp
        o=s.newton(d,Q,it=30)
        if o is None: continue
        if all(sqrt((o-g)@s.K0@(o-g)/E)>1e-3 for g in F): F.append(o);print('low degree',n,'flow',len(F),'distance %.4f'%sqrt((o-c)@s.K0@(o-c)/E),'trial',tr,flush=True)
    return s,F,tr
def transfer(s,c,S):
    """same field in the basis of the finer S: least squares at the points of S"""
    X,Y=S.X,S.Y;n=s.N;from numpy.polynomial import chebyshev as C
    # evaluate the coarse field through its values: refit by interpolation of the polynomials psi/b0^? on the coarse grid
    A=np.array([C.chebval(s.X,np.eye(n+3)[i])*C.chebval(s.Y,np.eye(n+3)[j]) for i in range(n+3) for j in range(n+3-i)]).T
    B=np.array([C.chebval(X,np.eye(n+3)[i])*C.chebval(Y,np.eye(n+3)[j]) for i in range(n+3) for j in range(n+3-i)]).T
    psi=c[:s.n1]@(s.Zp.T@s.f[0]);w=c[s.n1:]@s.f[0];o=[]
    for v,M in((psi,S.Zp.T@S.f[0]),(w,S.f[0])):
        q=np.linalg.lstsq(A,v,rcond=None)[0];vv=B@q;sw=np.sqrt(S.W);o.append(np.linalg.lstsq((M*sw).T,vv*sw,rcond=1e-12)[0])
    return np.concatenate(o)
def describe(S,c,c0,tag):
    e,L=T.zero_flux(S,c);e=e[np.argsort(-e.real)];g=S.newton(c,Q,it=6);print(tag,'dp %.4f'%S.G,'distance %.4f'%sqrt((c-c0)@S.K0@(c-c0)/S.E),'vortices',T.vort(S,c)[0],'leading',np.round(e[:4],3).tolist(),'unstable',int((e.real>1e-6).sum()),'real unstable',int(((e.real>1e-6)&(abs(e.imag)<1e-8)).sum()),'index',int(np.linalg.slogdet(L)[0]),'max u/U %.4f'%((c@S.B0['u'][2]).max()/(Q/(pi*a*b))),flush=True)
s,F,tr=low(16,0,150)
if len(F)<2: s,F2,tr2=low(18,1,200);F=F2;tr+=tr2
print('N',N,'phi',ph,'trials',tr,'flows at low degree',len(F),flush=True)
S=T.Tube(N,phi,Q,a,b,R).start();c0=S.steady();S.E=c0@S.K0@c0;describe(S,c0,c0,'FLOW 1');known=[c0]
def add(o):
    if o is not None and all(sqrt((o-g)@S.K0@(o-g)/S.E)>1e-3 for g in known): known.append(o);describe(S,o,c0,'FLOW %d'%len(known));return True
q=S.B0['u'][2]@S.W;nq=sqrt(q@q);n=len(c0)
def arc(c,sg,maxst=400):
    """follow the branch from flow rate 1 until it returns to 1 or leaves (0,1.3)"""
    lam=1.;V=S.field(S.B0,c);S.newton(c,Q,it=5);G=S.G;tp=None;ds=.03;out=[];mn=1.
    for k in range(maxst):
        V=S.field(S.B0,c);L=S.K0+S.conv(S.B0,V);A=np.block([[L,-q[:,None]/nq*T.mu],[q[None]/nq*T.mu,np.zeros((1,1))]]);r=np.r_[np.zeros(n),Q/nq*T.mu];dz=np.linalg.solve(A,r);dc=dz[:n];nm=sqrt(dc@S.K0@dc/S.E+1);sgn=sg if tp is None else np.sign(tp[0]@S.K0@dc/S.E+tp[1]);t=(sgn*dc/nm,sgn/nm)
        ok=False
        while not ok and ds>1e-5:
            x=c+ds*t[0];l=lam+ds*t[1];g=G
            for it in range(12):
                V=S.field(S.B0,x);L=S.K0+S.conv(S.B0,V);A=np.zeros((n+2,n+2));A[:n,:n]=L;A[:n,n]=-q/nq*T.mu;A[n,:n]=q/nq*T.mu;A[n,n+1]=-Q/nq*T.mu;A[n+1,:n]=t[0]@S.K0/S.E*T.mu;A[n+1,n+1]=t[1]*T.mu
                h=-np.r_[S.K0@x+S.res(V)-q*g,(q@x-l*Q)/nq*T.mu,(((x-c)@S.K0@t[0])/S.E+(l-lam)*t[1]-ds)*T.mu]
                try: d=np.linalg.solve(A,h)
                except np.linalg.LinAlgError: break
                x=x+d[:n];g+=d[n]*T.mu/nq;l+=d[n+1];e=sqrt(abs(d[:n]@S.K0@d[:n])/S.E)+abs(d[n+1])
                if not np.isfinite(e) or e>10: break
                if e<1e-9: ok=True;break
            if not ok: ds/=2
        if not ok: print('arc stopped at',lam);break
        if (lam-1)*(l-1)<0 and k>0: out.append(S.newton(c+(x-c)*(1-lam)/(l-lam),Q,it=20));
        if tp is not None and t[1]*tp[1]<0: print('fold near the fraction %.5f of the flow rate, Re %.1f'%(lam,lam*T.rho*Q/(pi*a*b)*2*sqrt(a*b)/T.mu),flush=True)
        if out and add(out[-1]) is None: pass
        if out and len(out)>=1 and l>1.0 and sg<0: 
            break
        cb=S.newton(c0*l if l<1.05 else c0,Q*l,it=30)
        if cb is not None: G1=S.G;print('PATH phi %g branch %d sg %d flow %.4f dp %.4f dp1 %.4f dist %.4f'%(ph,bn,sg,l,g,G1,sqrt((x-cb)@S.K0@(x-cb)/(cb@S.K0@cb))),flush=True)
        c,lam,G,tp=x,l,g,t;mn=min(mn,lam);ds=min(ds*(1.4 if it<5 else .8),.08)
        if lam<.02 or lam>1.3 or time.time()-t0>1000: break
    print('branch end: fraction %.4f least fraction %.4f steps %d'%(lam,mn,k+1),flush=True)
for g in F[1:]:
    o=S.newton(transfer(s,g,S),Q,it=40)
    if o is None: print('transfer failed');continue
    add(o)
for bn,o in enumerate(list(known[1:]),2): arc(o,-1)
for bn,o in enumerate(list(known[1:]),2):
    if time.time()-t0<800: arc(o,1)
print('TOTAL flows',len(known),'sum of the indices',sum(int(np.linalg.slogdet(T.zero_flux(S,z)[1])[0]) for z in known),'time %.0f'%(time.time()-t0))
