import numpy as np,scipy.sparse as sp,sys
from scipy.optimize import linprog,milp,LinearConstraint,Bounds
from net import load
N=load(sys.path[0]+'/data')
import os
SC=os.environ.get('DEMAND','1')
if SC.startswith('r'): _g=np.random.default_rng(int(SC[1:]));_f=lambda:float(_g.uniform(.8,1.2)) # every demand on its own, within 20 percent
else: _f=lambda:float(SC)
N['load']={k:(n,p*_f()) for k,(n,p) in N['load'].items()};N['wdem']={n:d*_f() for n,d in N['wdem'].items()}
PT=sum(p for _,p in N['load'].values());WT=sum(N['wdem'].values())
COMP=list(N['src'])+[l[0] for l in N['plink']]+list(N['pump'])+[l[0] for l in N['pipe']]
CI={c:i for i,c in enumerate(COMP)};NC=len(COMP)
pm={p:N['motor'][m] for p,m in N['dep'].items()}
node={}
def nd(a): return node.setdefault(a,len(node))
for l in N['plink']: nd(l[1]);nd(l[2])
for l in N['pipe']: nd(l[1]);nd(l[2])
for v in N['wdem']: nd(v)
# columns: name, node coefficients, lower, upper, value weight(power,water), component
C=[]
for s,(n,c) in N['src'].items(): C.append(({nd(n):1/PT},0,c,0,0,CI[s]))
for l in N['plink']: C.append(({nd(l[1]):-1/PT,nd(l[2]):1/PT},-PT*1.01,PT*1.01,0,0,CI[l[0]]))
for l in N['pipe']: C.append(({nd(l[1]):-1/WT,nd(l[2]):1/WT},-WT,WT,0,0,CI[l[0]]))
for n,p in N['load'].values(): C.append(({nd(n):-1/PT},0,p,1/PT,0,None))
for n,d in N['wdem'].items(): C.append(({nd(n):-1/WT},0,d,0,1/WT,None))
# pump: full design flow needs its motor power; pumped flow q<=cap uses motor power q/cap*0.23
for p,(n,cap) in N['pump'].items(): C.append(({nd(n):1/WT,nd(pm[p][0]):-pm[p][1]/cap/PT},0,cap,0,0,CI[p]))
A=sp.lil_matrix((len(node),len(C)))
for j,c in enumerate(C):
    for i,a in c[0].items(): A[i,j]=a
A=A.tocsr();lo=np.array([c[1] for c in C]);hi=np.array([c[2] for c in C],float);WP=np.array([c[3] for c in C]);WW=np.array([c[4] for c in C]);comp=np.array([-1 if c[5] is None else c[5] for c in C])
def dff(s,m,I):
    """work limits for jobs that m crews can all finish within s: sum f(t_i/s)<=m for dual feasible functions f"""
    out=[(I,(m+1e-9,lambda x:x/s))]
    for k in range(1,9): out.append((I,(m+1e-9,lambda x,k=k:(x/s if abs((k+1)*x/s-round((k+1)*x/s))<1e-6 else np.floor((k+1)*x/s)/k))))
    return out
def weights(a): return a*WP+(1-a)*WW
def value(failed,a=.5):
    f=np.isin(comp,list(failed)) if len(failed) else np.zeros(len(C),bool)
    r=linprog(-weights(a),A_eq=A,b_eq=np.zeros(A.shape[0]),bounds=np.c_[np.where(f,0,lo),np.where(f,0,hi)],method='highs');assert r.status==0
    return -r.fun
def best_repair(D,t,budgets,a=.5,avail=None,tl=60):
    """max service with a set of repairs z in D obeying every budget (list of (index list, capacity)). Returns upper bound, set."""
    D=list(D);n=len(C);k=len(D);pos={d:i for i,d in enumerate(D)}
    rows=[];rh=[]
    M=sp.lil_matrix((0,n+k));R=[]
    f=np.isin(comp,D);J=np.where(f)[0]
    U=sp.lil_matrix((2*len(J),n+k))
    for q,j in enumerate(J): U[2*q,j]=1;U[2*q,n+pos[comp[j]]]=-hi[j];U[2*q+1,j]=-1;U[2*q+1,n+pos[comp[j]]]=lo[j]
    B=sp.lil_matrix((len(budgets),n+k))
    for q,(I,cap) in enumerate(budgets):
        for i in I: B[q,n+pos[i]]=t[i] if not isinstance(cap,tuple) else cap[1](t[i])
    zu=np.ones(k) if avail is None else np.array([1. if avail[d] else 0. for d in D])
    r=milp(-np.r_[weights(a),np.full(k,-1e-7)],constraints=[LinearConstraint(sp.hstack([A,sp.csr_matrix((A.shape[0],k))]).tocsr(),0,0),LinearConstraint(U.tocsr(),-np.inf,0),LinearConstraint(B.tocsr(),-np.inf,[c[0] if isinstance(c,tuple) else c for _,c in budgets])],
        integrality=np.r_[np.zeros(n),np.ones(k)],bounds=Bounds(np.r_[lo,np.zeros(k)],np.r_[hi,zu]),options=dict(time_limit=tl,mip_rel_gap=1e-4))
    ub=-r.mip_dual_bound+1e-7*k if r.mip_dual_bound is not None else 1.
    z=[] if r.x is None else [D[i] for i in range(k) if r.x[n+i]>.5]
    return min(1.,ub),z
def worst(k,a=.5,protect=(),tl=900):
    """exact worst set of k failures: LP dual with failure indicators"""
    w=weights(a);m=A.shape[0];n=len(C)
    # dual: min sum hi*r+ - lo*r-  s.t. A'y + r+ - r- = w ; failing column j releases its row by Mz
    act=comp>=0;big=np.zeros(n)
    ymax=1.0*max(a,1-a)*1.0
    mv=max(ymax,1e-9)
    V={}
    At=A.T.tocsr();kmax=max((cap/WT)/(pm[p][1]/PT) for p,(n_,cap) in N['pump'].items())
    Y=max(a,(1-a)*kmax) # price bound of power; water price at most 1-a
    yub=np.full(m,1.-a)
    for nme,i in node.items():
        if nme.startswith('P'): yub[i]=Y
    for j in range(n): big[j]=float(abs(At[j]).multiply(yub).sum()) if act[j] else 0
    # variables y(m) in [-yub,0] (minus the price at each node), rp(n)>=0, rm(n)>=0, z(NC)
    I=sp.identity(n,format='csr');Z=sp.lil_matrix((n,NC))
    for j in range(n):
        if act[j]: Z[j,comp[j]]=big[j]
    # maximise w x : dual feasibility  A'y + rp >= w - Mz , and for free links also A'y - rm <= w + Mz
    con=[LinearConstraint(sp.hstack([At,I,sp.csr_matrix((n,n)),Z]).tocsr(),w,np.inf)]
    neg=(lo<0).astype(float)
    con.append(LinearConstraint(sp.hstack([At,sp.csr_matrix((n,n)),-I,-Z]).tocsr(),-np.inf,np.where(neg>0,w,np.inf)))
    con.append(LinearConstraint(sp.csr_matrix(np.r_[np.zeros(m+2*n),np.ones(NC)][None]),0,k))
    c=np.r_[np.zeros(m),hi,np.where(neg>0,-lo,0),np.zeros(NC)]
    zu=np.ones(NC);zu[list(protect)]=0
    r=milp(c,constraints=con,integrality=np.r_[np.zeros(m+2*n),np.ones(NC)],bounds=Bounds(np.r_[-yub,np.zeros(2*n+NC)],np.r_[np.zeros(m),np.full(2*n,np.inf),zu]),options=dict(time_limit=tl,mip_rel_gap=1e-6))
    S=[i for i in range(NC) if r.x[m+2*n+i]>.5];return r.fun,r.mip_dual_bound,S
