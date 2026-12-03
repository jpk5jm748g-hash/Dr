#!/usr/bin/env python3
"""Independent exact FLINT integer-jet matrices, finite cases only."""
from math import comb,factorial
import flint
def tuples(dim,bound):
    if dim==0:
        yield ()
    else:
        for v in range(bound+1):
            for t in tuples(dim-1,bound-v):
                yield (v,)+t
def level(k):
    d=0
    while (d+1)*(d+2)//2<=k:d+=1
    return d
def make(n,D):
    K=D*(D+3)//2
    rows=[a for a in tuples(n,K) if sum(level(v) for v in a)<=D]
    cols=list(tuples(2*n,D))
    assert len(rows)==len(cols)==comb(D+2*n,2*n)
    mat=[]
    for alpha in rows:
        row=[]
        for ab in cols:
            p=1
            for j in range(n):
                a,b=ab[j],ab[n+j]
                t=alpha[j]-a
                if t<0 or (b==0 and t>0):
                    p=0
                    break
                p*=comb(alpha[j],a)*factorial(a)*b**t
            row.append(p)
        mat.append(row)
    return flint.fmpz_mat(mat)
for n,D,expected in [(1,2,16),(2,2,256),(3,2,4096),(4,2,65536)]:
    c=int(make(n,D).det())
    assert c==expected,(n,D,c)
    print('PASS exact FLINT determinant',n,D,c,flush=True)
for n,D in [(3,3),(4,3)]:
    m=make(n,D)
    r=int(m.rank())
    assert r==comb(D+2*n,2*n),(n,D,r)
    print('PASS exact FLINT full rank',n,D,r,flush=True)
print('FLINT_VERSION',flint.__version__)
print('SCOPE finite cases; uniform proof separately in private manuscript')
