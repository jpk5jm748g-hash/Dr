"""R17 independent exact finite-size certificates; no assertion of universal sign removal."""
from fractions import Fraction as Q
from itertools import product, permutations, combinations
from math import factorial
import json, sys, sympy as sp

E = sp.Matrix([[4,1,-1],[1,3,1],[-1,1,4]]) / 4
n=3
M=2
r=Q(1,2)
EF=[[Q(int(E[i,j].p),int(E[i,j].q)) for j in range(n)] for i in range(n)]
def sign(p):
    return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
def occ_penalty(a,b):
    return sum(x==y for x in a for y in b)
def direct(p,q):
    a=list(combinations(range(n),p)); b=list(combinations(range(n),q))
    s=list(product(a,b))
    def minor(i,j):
        if not i:return Q(1)
        v=E.extract(i,j).det()
        return Q(int(v.p),int(v.q))
    K=[[minor(i,k)*minor(j,l)*r**occ_penalty(k,l) for k,l in s] for i,j in s]
    return sum(K[i][j]*K[j][i] for i in range(len(s)) for j in range(len(s)))
def loop(p,q):
    # Permuted distinguishable trace at two time cuts; opposite-spin
    # repulsion counts every pair, including intermediate coincidences.
    total=Q(0)
    for pu in permutations(range(p)):
      for pd in permutations(range(q)):
        perm=tuple(pu)+tuple(p+j for j in pd)
        val=Q(0)
        for x in product(range(n),repeat=p+q):
          end=tuple(x[j] for j in perm)
          wx=r**occ_penalty(x[:p],x[p:])
          for y in product(range(n),repeat=p+q):
            w=wx*r**occ_penalty(y[:p],y[p:])
            for i in range(p+q):w*=EF[y[i]][x[i]]*EF[end[i]][y[i]]
            val+=w
        total+=sign(pu)*sign(pd)*val
    return total/(factorial(p)*factorial(q))
checks=[]
for p,q in product(range(3),repeat=2):
    a,b=direct(p,q),loop(p,q)
    assert a==b and a>0,(p,q,a,b)
    checks.append({"p":p,"q":q,"exact_trace":str(a)})
# Whitened two-dimensional moment projector test (finite surrogate).
us=list(map(Q,[-2,-1,0,1,2]))
gam=[Q(1,12),Q(1,6),Q(1,2),Q(1,6),Q(1,12)]
assert sum(gam)==1 and sum(p*u for p,u in zip(gam,us))==0 and sum(p*u*u for p,u in zip(gam,us))==1
nu=[p*(1+u*u)/2 for p,u in zip(gam,us)]
assert sum(nu)==1
Ps=[[[1/(1+u*u),u/(1+u*u)],[u/(1+u*u),u*u/(1+u*u)]] for u in us]
bins=[[0,1],[2],[3,4]]
h=Q(1,2)
Qmat={}
psd_count=0
for B in bins:
    v=sum(nu[j] for j in B)
    A=[[sum(nu[j]*Ps[j][k][l] for j in B)/v for l in range(2)] for k in range(2)]
    H=[[A[k][l]+(h if k==l else 0) for l in range(2)] for k in range(2)]
    for j in B:
        D=[[H[k][l]-Ps[j][k][l] for l in range(2)] for k in range(2)]
        assert D[0][0]>=0 and D[1][1]>=0 and D[0][0]*D[1][1]>=D[0][1]**2
        Qmat[j]=[[v/(1+2*h) for v in row] for row in H]
        psd_count+=1
d=3
bits=list(product(range(2),repeat=d))
c=[Q(i-3) for i in range(2**d)]
Z=sum(v*v for v in c)
def contract(s,mat):
    w=Q(0)
    for i,b in enumerate(bits):
      for j,k in enumerate(bits):
        v=c[i]*c[j]
        for l in range(d):v*=mat[s[l]][b[l]][k[l]]
        w+=v
    for j in s:w*=2*nu[j]
    return w/Z
spv=sqv=Q(0); minratio=None; count=0
for s in product(range(5),repeat=d):
    p=contract(s,Ps); q=contract(s,Qmat)
    assert p>=0 and q>=p/(1+2*h)**d
    spv+=p;sqv+=q
    if p>0:
        rat=q/p
        minratio=rat if minratio is None else min(minratio,rat)
    count+=1
assert spv==sqv==1
# Elementary local gate moment obstruction: repulsion gives negative determinant.
assert Q(1)*Q(1,2)-Q(1)*Q(1)==-Q(1,2)
print(json.dumps({"status":"PASS","python":sys.version,"sympy":sp.__version__,
    "exact_loop_sectors":checks,"projector_psd_tests":psd_count,
    "pointwise_envelope_states":count,"min_q_over_p":str(minratio),
    "theoretical_min_ratio":str(1/(1+2*h)**d),
    "target_sum":str(spv),"proposal_sum":str(sqv),
    "repulsive_moment_determinant":"-1/2"},indent=2))
