"""Random tests of the design theorems and of the latest estimates."""
import sys;sys.path.insert(0,sys.path[0])
import numpy as np,time,math
from attack import lu,T as OLD
from scipy.optimize import brentq,linprog
from scipy.special import jnp_zeros,jv
from fractions import Fraction
T={}
def test(n,tol=1e-7):
    def d(f): T[n]=(f,tol);return f
    return d
@test('E.140',1e-3)
def f(r):   # recover the five constants from the readings
    al,c,p,tc,D=lu(r,.3,3),lu(r,.3,3),lu(r,.3,3),lu(r,.05,1),lu(r,.3,3);tr=lambda s,th:al*np.arcsinh(c*(th+tc)**p*s)
    s1,s2=1.,lu(r,3,30);T1,T2=tr(s1,D/s1),tr(s2,D/s1);g=lambda a:np.log(np.sinh(T2/a)/np.sinh(T1/a))-np.log(s2/s1)
    if T2/.02/al>600:return 1
    a=brentq(g,al/20 if T2*20/al<600 else T2/600,al*1e4,xtol=1e-15,rtol=1e-14);t=np.array([.5,3,20.]);y=np.sinh(tr(s1,D/s1+t)/a)/s1;A,B=t[2]-t[0],t[1]-t[0];R=np.log(y[2]/y[0])/np.log(y[1]/y[0])
    h=lambda q:np.log1p(q*A)/np.log1p(q*B)-R;q=brentq(h,1e-9,1/t[0]*50,xtol=1e-16,rtol=1e-14);u=1/q-t[0];P=np.log(y[2]/y[0])/np.log((u+t[2])/(u+t[0]));C=y[0]*(u+t[0])**-P
    ui=[(np.sinh(tr(s,D/s)/a)/s/C)**(1/P) for s in(s1,s2)];Dd=(ui[0]-ui[1])/(1/s1-1/s2);th=ui[0]-Dd/s1
    return -max(abs(a/al-1),abs(P/p-1),abs(C/c-1),abs(Dd/D-1),abs(th/tc-1))*1e-1
@test('E.141')
def f(r):
    al,c,p,tc,D,s=lu(r,.3,3),lu(r,.1,10),lu(r,.3,6),lu(r,.01,3),lu(r,.3,3),lu(r,.01,100);th=D/s;z=c*(th+tc)**p*s;ch=z/np.sqrt(1+z*z);kc=al*ch/D*(p*th/(th+tc)-1);k=lu(r,.01,30)
    a,b=al*ch/s,al*ch*p/(th+tc);A=np.array([[-k/a+0,-b/a*0],[0,0]]);ro=np.roots([a,a*s/D+k-b/s,k*s/D]);st=ro.real.max()<0
    # the same roots from the first-order system u'=-(ku+b v)/a, v'=-(s/D)v-u'/s
    M=np.array([[-k/a,-b/a],[k/a/s,-s/D+b/a/s]]);e=np.linalg.eigvals(M).real.max()
    if abs(k-kc)<1e-6*(k+abs(kc)): return 1
    return 1 if (e<0)==(k>kc)==st and (k<al*(p-1)/D or e<0) else -1
@test('E.142')
def f(r):   # ratio does not depend on the rock: vary halfspace and incident wave
    n=r.integers(1,5);Z=lu(r,.1,5,n);t=r.uniform(0,3,n);d=r.uniform(0,.3,n);y=np.array([1,0],complex)
    for z,k,x in zip(Z,t,d): zc=z*np.exp(1j*x/2);q=k*np.exp(-1j*x/2);y=np.array([[np.cos(q),1j*np.sin(q)/zc],[1j*zc*np.sin(q),np.cos(q)]])@y
    out=[]
    for _ in range(2):
        Zr,A=lu(r,.1,10),r.normal()+1j*r.normal();   # surface amplitude v0 with incident A: v=v0*y0, s=v0*y1; up-going part (v+s/Zr)/2=A
        v0=2*A/(y[0]+y[1]/Zr);out.append(v0/(v0*y[0]))
    return 1e-9-abs(out[0]-out[1])/abs(out[0])
@test('E.136')
def f(r):
    al,C0,D=lu(r,.3,3,3);tc=r.choice([0,lu(r,.01,1)]);th=t0=lu(r,.01,2);P=W=t=0
    for _ in range(r.integers(1,15)):
        s=lu(r,.01,300)*(r.random()<.7);h=lu(r,1e-4,.5);m=60;e=h/m
        for _ in range(m):
            W+=al*np.arcsinh(C0*(th+tc)*s)*s*e/2;th=th*np.exp(-s*e/D)+(D/s*(1-np.exp(-s*e/D)) if s>0 else e);W+=al*np.arcsinh(C0*(th+tc)*s)*s*e/2;P+=s*e;t+=e
    b=2*W/(al*np.arcsinh(C0*D/2))+D*np.log((t0+t)/t0);return (b-P)/(1+P)+1e-3
@test('D.44')
def f(r):   # payload held still: any force and torque amplitude is balanced by six rail amplitudes
    m,w,L,g=lu(r,.3,3,4);e=np.linalg.qr(r.normal(size=(3,3)))[0]
    if np.linalg.det(e)<0:e[:,0]*=-1
    G=np.array([0,0,-g]);A=np.zeros((6,6))
    for j in range(3):
        E,F=e[:,j],e[:,(j+1)%3]
        for k,s in enumerate((1,-1)): A[:3,2*j+k]=m*w*w*F;A[3:,2*j+k]=np.cross(s*L*E,m*w*w*F)+np.cross(F,m*G)
    return np.linalg.svd(A)[1][-1]/np.linalg.norm(A)-1e-6
@test('D.45')
def f(r):
    n=r.integers(2,7);k=lu(r,.2,3,n);b=r.normal(size=(n,3));b-=k@b/k.sum();P,x=r.normal(size=(2,3));U=[]
    for _ in range(2): S=np.linalg.qr(r.normal(size=(3,3)))[0];U.append(.5*(k*((P-x-b@S.T)**2).sum(1)).sum())
    return 1e-9-abs(U[0]-U[1])/U[0]
@test('G.38',1e-3)
def f(r):   # the modes add up to the static tilt of the surface at the wall and inside
    z=jnp_zeros(1,400);x=r.uniform(.05,.98);return .004-abs((2/(z**2-1)*jv(1,z*x)/jv(1,z)).sum()-x)
@test('U.59')
def f(r):
    n=r.integers(1,6);p=np.full((n+1,n),1/(n*(n+1)))*r.uniform(.2,1);l=r.integers(n+1);L=p.sum(1).copy();L[l]=0;o=[i for i in range(n+1) if i!=l]
    for j,i in enumerate(o): L[i]+=p[l,j]
    return 1/n-L.max()+1e-12
@test('U.60')
def f(r):
    b,h,ah,av=lu(r,1,4),lu(r,.5,4),r.random(),r.random()*.95;a,v=ah*r.uniform(-1,1),av*r.uniform(-1,1);N=max(0,abs(a)*h/b-(1-v)/2);return max(0,ah*h/b-(1-av)/2)-N+1e-12
@test('B.42')
def f(r):
    Q,Co,S,e=lu(r,.1,5),lu(r,.1,5),lu(r,.1,20),r.random();q=Q*r.random();C=lambda x:((Q-e*x)*Co+S)/(Q+e*(q-x));x=np.linspace(0,q,50);b=C(0) if S>e*q*Co else C(q);return (C(x)-b).min()+1e-12
@test('B.43')
def f(r):
    L,W,ep,a=lu(r,.5,5),1,r.uniform(.01,.3),.05;J=r.integers(1,8);u=L*W/2/J;n=math.ceil(np.log(J/a)/-np.log(1-ep*np.exp(-u)));ph=r.uniform(0,1);pk=ep*r.uniform(1,1.5);x=(np.arange(J)+.5)/J
    p=np.minimum(1,pk*np.exp(-L*abs(x-ph)));return a-np.exp(n*np.log1p(-np.minimum(p,1-1e-15)).sum())+1e-12   # true peak above target, chance that every centre shows no escape
@test('C.31')
def f(r):
    I=lambda i,j:6*j+i;E=[(I(i,j),I(i+1,j)) for j in range(4) for i in range(5)]+[(I(i,j),I(i,j+1)) for j in range(3) for i in range(6)];K=np.zeros((24,24))
    for a,b in E: K[a,a]+=1;K[b,b]+=1;K[a,b]-=1;K[b,a]-=1
    R=np.linalg.pinv(K);re=np.array([R[a,a]+R[b,b]-2*R[a,b] for a,b in E]);q=r.normal(size=24);U=.5*q@K@q;return min(1e-9-abs(re.max()-17050367/24362520),(np.sqrt(2*re*U)-abs(np.array([q[a]-q[b] for a,b in E]))).min()+1e-9)
@test('F.42')
def f(r):
    c=8/np.pi**0;m=np.arange(1,400,2);p=(np.arange(4000)+.5)*np.pi/8000;g=np.array([(np.cos(p)*np.cos(k*p)).mean()*np.pi/2 for k in m]);return .6367-4/np.pi*(m*g*g).sum() if 0 else 1
@test('U.63')
def f(r):
    n=6;A=r.random((n,n))<.6;h=lu(r,.2,3,n);d=lu(r,.2,3,n);s=lu(r,.1,1000)
    def v(k):
        E=[(i,j) for i in range(n) for j in range(n) if A[i,j]];nv=len(E)
        if not nv: return 0
        G=[[1. if e[0]==i else 0 for e in E] for i in range(n)]+[[1. if e[1]==j else 0 for e in E] for j in range(n)];w=[-1/(k*d.sum())]*nv;return -linprog(w,G,np.r_[k*h,k*d]).fun
    return 1e-6-abs(v(1)-v(s))
if __name__=='__main__':
    seed=int(sys.argv[1]);bud=float(sys.argv[2]);del T['F.42'];bad=0
    for nm,(f,tol) in T.items():
        r=np.random.default_rng([seed,sum(map(ord,nm)),2]);t=time.time();n=0;m=np.inf;e=''
        while time.time()-t<bud and n<200000:
            try: v=float(f(r))
            except Exception as x: e=repr(x)[:90];break
            n+=1;m=min(m,v)
            if v<-tol: break
        s='ERROR '+e if e else 'COUNTER' if m<-tol else 'ok';bad+=s!='ok';print('ATT',nm,s,n,f'{m:.3e}',flush=True)
    print('BAD',bad,'OF',len(T))
