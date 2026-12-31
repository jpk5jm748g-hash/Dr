"""Second, independent computation of the worst failures of Shelby County: every set of three components one by one,
by connected components of the two networks and a small allocation problem per case. No integer program, no duality."""
import sys,itertools,json,numpy as np
from scipy.optimize import linprog
from net import load
N=load(sys.path[0]+'/data');I,K=int(sys.argv[1]),int(sys.argv[2])
S=list(N['src']);PL=N['plink'];PU=list(N['pump']);WL=N['pipe'];CO=S+[l[0] for l in PL]+PU+[l[0] for l in WL];n=len(CO);print('components',n)
PN=sorted({x for l in PL for x in l[1:3]}|{v[0] for v in N['src'].values()}|{v[0] for v in N['load'].values()}|{v[0] for v in N['motor'].values()});WN=sorted({x for l in WL for x in l[1:3]}|set(N['wdem'])|{v[0] for v in N['pump'].values()})
pi={a:i for i,a in enumerate(PN)};wi={a:i for i,a in enumerate(WN)}
LD=np.zeros(len(PN));
for a,p in N['load'].values(): LD[pi[a]]+=p
WD=np.zeros(len(WN))
for a,d in N['wdem'].items(): WD[wi[a]]+=d
PT,WT=LD.sum(),WD.sum()
def lab(m,E):
    p=list(range(m))
    def f(x):
        while p[x]!=x: p[x]=p[p[x]];x=p[x]
        return x
    for a,b in E: p[f(a)]=f(b)
    return [f(x) for x in range(m)]
pe=[(pi[l[1]],pi[l[2]]) for l in PL];we=[(wi[l[1]],wi[l[2]]) for l in WL];cp={};cw={};cs={}
def P(F):
    if F not in cp: cp[F]=lab(len(PN),[e for k,e in enumerate(pe) if len(S)+k not in F])
    return cp[F]
o1=len(S)+len(PL);o2=o1+len(PU)
def W(F):
    if F not in cw: cw[F]=lab(len(WN),[e for k,e in enumerate(we) if o2+k not in F])
    return cw[F]
def loss(F):
    F=set(F);a=P(frozenset(x for x in F if len(S)<=x<o1));b=W(frozenset(x for x in F if x>=o2));cap={};ld={};wd={}
    for k,s in enumerate(S):
        if k not in F: c=a[pi[N['src'][s][0]]];cap[c]=cap.get(c,0)+N['src'][s][1]
    for i,x in enumerate(LD): ld[a[i]]=ld.get(a[i],0)+x
    for i,x in enumerate(WD): wd[b[i]]=wd.get(b[i],0)+x
    pm=[]
    for k,p in enumerate(PU):
        if o1+k in F: continue
        w,c=N['pump'][p];mn,mp=N['motor'][N['dep'][p]];pm.append((b[wi[w]],c,a[pi[mn]],mp/c))
    pc=list(ld);wc=[w for w in wd if wd[w]>0];v=0
    # variables: power served per part, flow per pump, water served per part
    nv=len(pc)+len(pm)+len(wc);c=np.r_[-np.full(len(pc),.5/PT),np.zeros(len(pm)),-np.full(len(wc),.5/WT)];A=[];B=[]
    key=(tuple(sorted((round(cap.get(q,0),6),round(ld[q],6),tuple(j for j,z in enumerate(pm) if z[2]==q)) for q in pc)),tuple(sorted((round(wd[q],6),tuple(j for j,z in enumerate(pm) if z[0]==q)) for q in wc)),len(pm),tuple(z[1] for z in pm))
    if key in cs: return cs[key]
    for i,q in enumerate(pc):
        r=np.zeros(nv);r[i]=1
        for j,z in enumerate(pm):
            if z[2]==q: r[len(pc)+j]=z[3]
        A.append(r);B.append(cap.get(q,0))
    for i,q in enumerate(wc):
        r=np.zeros(nv);r[len(pc)+len(pm)+i]=1
        for j,z in enumerate(pm):
            if z[0]==q: r[len(pc)+j]=-1
        A.append(r);B.append(0)
    z=linprog(c,np.array(A),B,bounds=[(0,ld[q]) for q in pc]+[(0,x[1]) for x in pm]+[(0,wd[q]) for q in wc],method='highs');assert z.status==0
    cs[key]=1+z.fun;return cs[key]
l0=loss(())
if I==0:
    s=[loss((i,))-l0 for i in range(n)];p={c:loss(c)-l0 for c in itertools.combinations(range(n),2)};q=np.array(list(p.values()))
    print('INTACT',l0,'SINGLE zero',sum(x<1e-7 for x in s),'max',max(s),CO[int(np.argmax(s))],'PAIR',len(q),'zero',(q<1e-7).sum(),'max',q.max(),[CO[i] for i in max(p,key=p.get)],'mean',np.mean(s),q.mean())
    from scipy.optimize import milp,LinearConstraint,Bounds
    for th in(.06,.05,.04):
        A=[[1. if i in c else 0. for i in range(n)] for c,x in p.items() if x>th+1e-9];r=milp(np.ones(n),constraints=LinearConstraint(np.array(A),1,np.inf),integrality=np.ones(n),bounds=Bounds(0,1));print('HIT',th,len(A),round(r.fun),r.mip_dual_bound)
m=(-1,);cnt=z=0;big=[]
for k,c in enumerate(itertools.combinations(range(n),3)):
    if k%K!=I: continue
    x=loss(c)-l0;cnt+=1;z+=x<1e-7
    if x>m[0]: m=(x,c)
    if x>.1+1e-9: big.append(c)
print('SHARD',I,cnt,'zero',z,'max',m[0],[CO[i] for i in m[1]],'states',len(cs));print('BIG',json.dumps([[CO[i] for i in c] for c in big]))
