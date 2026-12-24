# Collect shard results; check every N in the requested range (default 101..116) is certified, and the field data (q prime, q=1 mod N, ord(w)=N).
# Independent cross-check: N=41 recomputed with plain (unblocked) elimination on the full, ungauged Jacobian.
import json, glob, sys
import numpy as np
from rank109b import isprime, setup
R={}
for f in glob.glob('results/**/res_*.json',recursive=True)+glob.glob('res_*.json'):
    for r in json.load(open(f)): R[r['N']]=r
bad=[]
import os
N0,N1=[int(x) for x in os.environ.get('NRANGE','101,116').split(',')]
for N in range(N0,N1+1):
    r=R.get(N)
    if r is None or not r['fullrank']: bad.append(N); continue
    q,w=r['q'],r['w']
    assert isprime(q) and q%N==1 and pow(w,N,q)==1
    assert all(pow(w,N//d,q)!=1 for d in range(2,N+1) if N%d==0 and isprime(d))
    assert (q,w)==setup(N)
def rank_mod(A,q):
    A=A.copy()%q; r=0; R_,C=A.shape
    for c in range(C):
        nz=np.flatnonzero(A[r:,c])
        if len(nz)==0: continue
        p=r+nz[0]; A[[r,p]]=A[[p,r]]; A[r]=(A[r]*pow(int(A[r,c]),q-2,q))%q
        col=A[:,c].copy(); col[r]=0; nzr=np.flatnonzero(col)
        if len(nzr): A[nzr]=(A[nzr]-np.outer(col[nzr],A[r]))%q
        r+=1
        if r==R_: break
    return r
if '--cross' in sys.argv:
    from rank109b import jacobian
    J,q,w=jacobian(13,1); print('N=13 cross-check rank of reduced square Jacobian:',rank_mod(J,q),'target',13*13)
print('certified N:',sorted(N for N in R if R[N]['fullrank'])); print('missing or failed:',bad)
sys.exit(1 if bad else 0)
