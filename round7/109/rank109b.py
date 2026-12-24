# Exact certificate: det of the gauge-reduced square Jacobian of Phi(d_1..d_{N+1}) = D_{N+1} W ... D_1 W
# over F_q (q prime, q = 1 mod N, w of multiplicative order N), via blocked LU mod q with exact float64 matmuls.
# Columns kept: all N entries of mask L=N+1, and entries i=1..N-1 of masks 1..N (entry 0 dropped: gauge).
import numpy as np, sys, time
def isprime(n):
    if n<2: return False
    i=2
    while i*i<=n:
        if n%i==0: return False
        i+=1
    return True
def setup(N, qmin=10**6):
    q=N*(qmin//N)+1
    while not isprime(q): q+=N
    fac=[d for d in range(2,N+1) if N%d==0 and isprime(d)]
    for g in range(2,q):
        w=pow(g,(q-1)//N,q)
        if all(pow(w,N//d,q)!=1 for d in fac): return q,w
def mmf(X,Y,q):
    # exact (X @ Y) mod q for 0<=entries<q, inner dimension chunked so sums stay < 2^53
    Xf=X.astype(np.float64); Yf=Y.astype(np.float64)
    ch=max(1,int(2**52//((q-1)**2)))
    out=np.zeros((X.shape[0],Y.shape[1]),dtype=np.int64)
    for s in range(0,X.shape[1],ch):
        out=(out+np.fmod(Xf[:,s:s+ch]@Yf[s:s+ch],q).astype(np.int64))%q
    return out
def jacobian(N,seed):
    q,w=setup(N); L=N+1; rng=np.random.default_rng(seed)
    W=np.array([[pow(w,(j*k)%N,q) for k in range(N)] for j in range(N)],dtype=np.int64)
    D=[rng.integers(1,q,N).astype(np.int64) for _ in range(L)]
    S=[None]*L; cur=W.copy()
    for l in range(L):
        S[l]=cur; cur=mmf(W,(D[l][:,None]*cur)%q,q)
    P=[None]*L; cur=np.eye(N,dtype=np.int64)
    for l in range(L-1,-1,-1):
        P[l]=cur; cur=mmf((cur*D[l][None,:])%q,W,q)
    n=N*N; J=np.empty((n,n),dtype=np.int64); c=0
    for l in range(L):
        for i in range(N):
            if l<L-1 and i==0: continue
            J[:,c]=(np.outer(P[l][:,i],S[l][i,:])%q).ravel(); c+=1
    assert c==n
    return J,q,w
def lu_full_rank(A,q,b=128):
    # returns (True, det mod q) if A (n x n) is invertible mod q, else (False, column of failure)
    A=A.copy(); n=A.shape[0]; det=1
    for c0 in range(0,n,b):
        c1=min(n,c0+b)
        for j in range(c0,c1):
            col=A[j:,j]; nz=np.flatnonzero(col)
            if len(nz)==0: return False,j
            p=j+nz[0]
            if p!=j: A[[j,p]]=A[[p,j]]; det=-det
            piv=int(A[j,j]); det=(det*piv)%q; inv=pow(piv,q-2,q)
            l=(A[j+1:,j]*inv)%q; A[j+1:,j]=l
            if j+1<c1:
                A[j+1:,j+1:c1]=(A[j+1:,j+1:c1]-(l[:,None]*A[j,j+1:c1][None,:])%q)%q
        if c1<n:
            bb=c1-c0; Linv=np.eye(bb,dtype=np.int64)
            L11=A[c0:c1,c0:c1]
            for k in range(bb):   # forward substitution: Linv = L11^{-1} (unit lower)
                Linv[k+1:]=(Linv[k+1:]-(L11[k+1:,k][:,None]*Linv[k][None,:])%q)%q
            U12=mmf(Linv,A[c0:c1,c1:],q); A[c0:c1,c1:]=U12
            A[c1:,c1:]=(A[c1:,c1:]-mmf(A[c1:,c0:c1],U12,q))%q
    return True,det%q
if __name__=='__main__':
    N0,N1=int(sys.argv[1]),int(sys.argv[2]); seed=int(sys.argv[3]) if len(sys.argv)>3 else 1
    for N in range(N0,N1+1):
        t=time.time(); J,q,w=jacobian(N,seed); ok,d=lu_full_rank(J,q)
        print(N,'q',q,'w',w,'seed',seed,'fullrank',ok,'det',d,'sec',round(time.time()-t,1),flush=True)
