import numpy as np, itertools, sys
N=8
def cyc(i,j):
    d=abs(i-j); return min(d,N-d)
G=np.array([[2.0**(-2*cyc(i,j)**2) for j in range(N)] for i in range(N)])
b=np.array([(i+2)**2 for i in range(N)],float)
E=np.zeros((N,N))
for i in range(N):
    E[i,(i+1)%N]-=0.125; E[(i+1)%N,i]-=0.125
A=np.linalg.inv(G); EPS=0.25
PERM=np.array(list(itertools.permutations(range(N))))         # (40320,8)
absA=np.abs(A); rowpad=absA.sum(1)*EPS                        # slack of |A(d-b)| over the Weyl box
def prefilter(y):
    Y=y[PERM]                                                  # (M,8) candidate diagonals (centres)
    V=(Y-b)@A.T                                                # (M,8)
    ok=np.ones(len(PERM),bool)
    ok&= (V-rowpad<=8).all(1) & (V+rowpad>=-8).all(1)
    ok&= (Y[:,0]+EPS>=3)&(Y[:,1]+EPS>=3)
    return np.where(ok)[0]
def solve_pi(y,perm,iters=300,tol=1e-14):
    d=y[list(perm)].astype(float).copy()
    last=1.0
    for _ in range(iters):
        w=np.linalg.eigvalsh(np.diag(d)+E)
        step=y[list(perm)]-w[list(perm)]
        d=d+step; last=np.max(np.abs(step))
        if last<tol: break
    w=np.linalg.eigvalsh(np.diag(d)+E)
    return d,max(abs(w[list(perm)]-y[list(perm)])),last
def count(y,report=False):
    y=np.sort(np.asarray(y,float))
    gap=float(np.min(np.diff(y)))
    cand=prefilter(y)
    n=0; margins=[]
    for c in cand:
        perm=PERM[c]
        d,res,last=solve_pi(y,perm)
        if res>1e-9: continue
        u=A@(d-b)
        m=min(8-np.max(np.abs(u)), d[0]-3, d[1]-3)
        margins.append(m)
        if m>=0: n+=1
    return n,gap,len(cand),(min(abs(np.array(margins))) if margins else None)
if __name__=='__main__':
    y1=np.linalg.eigvalsh(np.diag(b)+E)
    y2=np.array([4,9,16,25,36,49,64,91],float)
    print('endpoints: N(lambda(K(b)))=%d   N(section41 target)=%d'%(count(y1)[0],count(y2)[0]))
    print(' t      minimum gap   candidates   N   smallest |margin|')
    for t in np.linspace(0,1,21):
        y=(1-t)*y1+t*y2
        n,gap,nc,m=count(y)
        print('  %.2f   %10.4f   %6d    %d   %s'%(t,gap,nc,n,('%.4f'%m) if m is not None else '-'))
