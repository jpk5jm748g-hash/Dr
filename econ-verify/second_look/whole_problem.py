"""Theorem 66.4: P* <= p_n <= P* + exp(-c n).
(A) b(S) = max over state prices of sum_{s in S} m(s)D(s) against a direct linear program for the cheapest cover.
(B) one class, public states, complete or incomplete markets: exact p_n (best rule and best portfolio) against P*."""
import numpy as np, itertools as I
from scipy.optimize import linprog
from scipy.stats import binom
rng=np.random.default_rng(1)
# (A)
worst=0;n=0
for _ in range(3000):
    S=rng.integers(2,6);J=rng.integers(1,S+1);X=rng.integers(0,6,(S,J)).astype(float);X[:,0]=1
    m0=rng.random(S)+.05;q=X.T@m0;D=rng.normal(size=S);G=rng.random(S)<.6
    need=np.where(G,D,0.)
    a=linprog(q,A_ub=-X,b_ub=-need,bounds=[(None,None)]*J);b=linprog(-need,A_eq=X.T,b_eq=q,bounds=[(0,None)]*S)
    assert a.status==0 and b.status==0;worst=max(worst,abs(a.fun+b.fun));n+=1
print('cover price: %d cases, largest difference %.1e'%(n,worst))
# (B) gains -1 w.p. pl(s) else hi(s): virtual gains psi_low=-1-(hi+1)(1-pl)/pl, psi_high=hi
def best(n,pl,hi,x):
    "largest adoption probability with outside money x per head: max E q, E[q(S+n x)]>=0"
    k=np.arange(n+1);pr=binom.pmf(k,n,pl);v=k*(-1-(hi+1)*(1-pl)/pl)+(n-k)*hi+n*x
    o=np.argsort(-v);v=v[o];pr=pr[o];c=np.cumsum(pr*v);ok=c>=-1e-12
    if ok.all():return 1.
    j=np.argmin(ok);p=pr[:j].sum();r=c[j-1] if j else 0.
    return min(1.,p+r/(-v[j]))
def run(pi,m,pl,hi,b,ns):
    "complete market with state prices m; the class needs D=1 per head in every state"
    S=len(pi);P=max(sum(pi[s] for s in G) for r in range(S+1) for G in I.combinations(range(S),r) if sum(m[s] for s in G)<=b+1e-12)
    out=[]
    for n in ns:
        g=np.linspace(0,1,201);tab=np.array([[best(n,pl[s],hi[s],x) for x in g] for s in range(S)])
        # knapsack over the grid of money
        W=int(round(b/min(m)*200))+1;B=np.arange(0,int(round(b*1000))+1);val=np.zeros(len(B))
        for s in range(S):
            cost=np.ceil(g*m[s]*1000-1e-9).astype(int);new=np.zeros(len(B))-1
            for j,cst in enumerate(cost):
                if cst<len(B):new[cst:]=np.maximum(new[cst:],val[:len(B)-cst]+pi[s]*tab[s,j])
            val=new
        out.append(val.max())
    return P,out
for pi,m,b in (([.5,.3,.2],[.3,.4,.3],.5),([.4,.4,.2],[.2,.5,.3],.6),([.25]*4,[.1,.2,.3,.4],.55)):
    S=len(pi);pl=[.3+.1*s for s in range(S)];hi=[1.5]*S;ns=(5,20,80,320,1280);P,o=run(pi,m,pl,hi,b,ns)
    print('P* %.3f'%P,' p_n for n =',ns,':',' '.join('%.4f'%x for x in o))
