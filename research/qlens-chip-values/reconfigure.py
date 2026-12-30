"""Joint setting of all heaters for a chip with imperfect couplers: least squares over the 312 phases (Gauss-Newton with damping).  Target: every output row of Section 13 up to its phase."""
import numpy as np,math,cmath,sys
from tolerance import E,D,build,BS,ref
N=len(E); C0=ref()[:,:4]; I=[e[0] for e in E]
# start: ideal phases of each element  M = diag(x,y) B diag(e^{i t},1) B diag(e^{i p},1), output phases x,y pushed forward
import tolerance as T
def forward(t,p,d1,d2,J=False):
    X=np.eye(28,4,dtype=complex); S=[]
    for n in range(N):
        i=I[n]; S.append(X[[i,i+1]].copy()); X[[i,i+1]]=BS(d2[n])@np.diag([cmath.exp(1j*t[n]),1])@BS(d1[n])@np.diag([cmath.exp(1j*p[n]),1])@X[[i,i+1]]
    if not J: return X
    G=np.zeros((28,4,2*N),complex); L=np.eye(28,dtype=complex)
    for n in range(N-1,-1,-1):
        i=I[n]; a=S[n]; q=np.diag([cmath.exp(1j*p[n]),1]); m=np.diag([cmath.exp(1j*t[n]),1]); B1,B2=BS(d1[n]),BS(d2[n]); b=B1@q@a; db=np.array([1j*cmath.exp(1j*t[n])*b[0],0*b[1]]); G[:,:,n]=L[:,[i,i+1]]@B2@db; c=np.array([1j*cmath.exp(1j*p[n])*a[0],0*a[1]]); G[:,:,N+n]=L[:,[i,i+1]]@B2@m@B1@c; L[:,[i,i+1]]=L[:,[i,i+1]]@B2@m@B1@q
    return X,G
def start():
    d=D.copy(); t=np.zeros(N); p=np.zeros(N)
    for n,(i,j,G) in enumerate(E):
        A=G@np.diag([d[i],d[j]]); th=math.atan2(abs(A[0,0]),abs(A[0,1])); Z=BS(0)@np.diag([cmath.exp(2j*th),1])@BS(0); ph=lambda c:c/abs(c)
        big=abs(A[0,1])>1e-9; x=ph(A[0,1]/Z[0,1]) if big else 1.; q=ph(A[0,0]/Z[0,0]/x) if abs(A[0,0])>1e-9 else 1.; y=ph(A[1,0]/Z[1,0]/q) if big else ph(A[1,1]/Z[1,1]); t[n]=2*th; p[n]=cmath.phase(q); d[i],d[j]=x,y
    return t,p
def rowerr(C): return max(np.linalg.norm(np.outer(a.conj(),a)-np.outer(b.conj(),b)) for a,b in zip(C,C0))
def opt(t,p,d1,d2,it=60):
    x=np.concatenate([t,p]); lam=1e-2
    def res(X): ph=np.sum(X*C0.conj(),1); ph=ph/np.abs(ph); return X*ph.conj()[:,None]-C0,ph
    X,G=forward(x[:N],x[N:],d1,d2,True); r,ph=res(X); f=np.sum(abs(r)**2)
    for k in range(it):
        A=G*ph.conj()[:,None,None]; Pj=A.reshape(112,-1); O=np.zeros((112,28),complex)
        for a in range(28): O[4*a:4*a+4,a]=1j*(X[a]*ph[a].conj())
        Jm=np.hstack([Pj,O]); Jr=np.vstack([Jm.real,Jm.imag]); b=np.concatenate([r.ravel().real,r.ravel().imag]); H=Jr.T@Jr; s=-np.linalg.solve(H+lam*np.eye(len(H)),Jr.T@b); y=x+s[:2*N]; X2,G2=forward(y[:N],y[N:],d1,d2,True); r2,ph2=res(X2); f2=np.sum(abs(r2)**2)
        if f2<f: x,X,G,r,ph,f=y,X2,G2,r2,ph2,f2; lam=max(lam/4,1e-9)
        else: lam*=5
        if f<1e-24: break
    return x,X,f,k
if __name__=='__main__':
    t,p=start(); print('check start',rowerr(forward(t,p,np.zeros(N),np.zeros(N)))); rng=np.random.default_rng(3)
    for com,ind in ((.02,.01),(-.02,.01),(.05,.01),(-.05,.01),(.08,.02),(-.08,.02),(.12,.02),(-.12,.02)):
        o=[]
        for q in range(3):
            d1=com+rng.normal(0,ind,N); d2=com+rng.normal(0,ind,N); best=None
            for st in range(4):
                x,X,f,k=opt(t+rng.normal(0,.05+.1*st,N),p+rng.normal(0,.05+.1*st,N),d1,d2,150)
                if best is None or f<best[0]: best=(f,rowerr(X),k)
                if f<1e-20: break
            o.append(best)
        print('RECONFIGURE common %.2f individual %.2f'%(com,ind),['%.1e row error %.1e (%d steps)'%b for b in o],flush=True)
