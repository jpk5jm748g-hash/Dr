import sys,json,itertools,time,math
from model import *
mode=sys.argv[1];T0=time.time();out={}
def P(*a): print(round(time.time()-T0),*a,flush=True)
nm=lambda S:[COMP[i] for i in S]
if mode=='pairs':
    sh,ns=int(sys.argv[2]),int(sys.argv[3])
    base={a:value([],a) for a in(1.,0.,.5)};P('intact',base,'components',NC)
    if sh==0:
        s=sorted(((1-value([i]),1-value([i],1.),1-value([i],0.),COMP[i]) for i in range(NC)),reverse=True);out['single']=s;P('single',s[:12])
    L=[]
    for q,(i,j) in enumerate(itertools.combinations(range(NC),2)):
        if q%ns==sh: L.append((i,j,1-value([i,j])))
    out['pairs']=L;P('done',len(L),max(L,key=lambda x:x[2]))
if mode=='worst':
    a=float(sys.argv[2])
    for k in range(1,9):
        f,b,S=worst(k,a);v=value(S,a);P('worst a=%g k=%d loss %.6f certified loss<= %.6f check %.6f'%(a,k,1-f,1-b,1-v),nm(S));out[k]=(1-f,1-b,1-v,nm(S))
        if time.time()-T0>1300: break
if mode=='repair':
    pga=float(sys.argv[2]);seeds=range(int(sys.argv[3]),int(sys.argv[4]));mP,mW=5,3
    hz={}
    for l in open(sys.path[0]+'/data/hazus.csv').read().split('\n')[1:]:
        r=l.split(',')
        if len(r)>6: hz.setdefault(r[1],[]).append((float(r[4]),float(r[5]),float(r[6]),r[2]))
    Phi=lambda x:.5*(1+math.erf(x/2**.5));length={l[0]:l[4] for l in N['pipe']}
    res=[]
    for sd in seeds:
        g=np.random.default_rng(1000*int(pga*100)+sd);t={}
        for i,c in enumerate(COMP):
            if c.startswith('W_PMA'):
                pgv=100*pga/2.54 # inch/s, 100 cm/s per g (declared); breaks are 20 percent of repairs, 0.00187 PGV per 1000 ft
                rate=.2*.00187*pgv*length[c]*3.2808
                if g.random()<1-math.exp(-rate): t[i]=.3
                continue
            key='P_EG' if c.endswith('EG') else 'P_TF' if c.startswith('P_TF') else 'P_L' if c.startswith('P_L') else 'W_WP'
            u=g.random();d=None
            for med,be,rec,st in hz[key]:
                if u<Phi(math.log(pga/med)/be) and st!='Slight': d=rec
            if d: t[i]=d
        D=sorted(t)
        if not D: continue
        IP=[i for i in D if COMP[i].startswith('P')];IW=[i for i in D if COMP[i].startswith('W')]
        full=1.;v0=value(D)
        cache={}
        def v(S):
            k=frozenset(S)
            if k not in cache: cache[k]=value([d for d in D if d not in k])
            return cache[k]
        def sched(order,dur=t,assign=None):
            """list schedule; returns lost service-days"""
            ev=[]
            for I,m in((set(IP),mP),(set(IW),mW)):
                free=[0.]*m
                for i in order:
                    if i in I: q=min(range(m),key=lambda x:free[x]);free[q]+=dur[i];ev.append((free[q],i))
            ev.sort();S=[];last=0;loss=0
            for e,i in ev: loss+=(1-v(S))*(e-last);last=e;S.append(i)
            return loss
        wp=sum(t[i] for i in IP);ww=sum(t[i] for i in IW);H=max(wp/mP,ww/mW,max(t.values()))
        # lower bound on every schedule: at time s the finished jobs fit in m*s crew days and none lasts longer than s
        T_=sorted(set(t.values()));grid=np.array(sorted({0.,H}|{round(sum(c),4) for r in range(1,5) for c in itertools.combinations_with_replacement(T_,r)}|{1.1**j for j in range(-8,50)}));grid=grid[(grid<=H+1e-9)];keep=[0.];[keep.append(x) for x in grid[1:] if x-keep[-1]>max(.03*x,.05) or x in T_];grid=np.array(keep+[H*1.5,H*2,H*3])
        lb=0;first={i:1e9 for i in D};ub_prev=v0
        for q in range(len(grid)-1):
            s=grid[q+1]-1e-5
            ub,z=best_repair(D,t,dff(s,mP,IP)+dff(s,mW,IW),avail={d:t[d]<=s for d in D},tl=30)
            # on [grid[q],s) jobs finished strictly before s: use ub at s
            lb+=(1-min(ub,1))*(grid[q+1]-grid[q])
            for i in z: first[i]=min(first[i],s)
            if ub>1-1e-5 and len(z)>0: break
        cost={}
        sep={}
        # orders
        o1=sorted(D,key=lambda i:(first[i],t[i]))
        def greedy(a):
            S=[];rem=list(D)
            def val(X): return value([d for d in D if d not in X],a)
            cur=val(S)
            while rem:
                bst=max(rem,key=lambda i:((val(S+[i])-cur)/t[i],-first[i] if a==.5 else 0,-t[i]));S.append(bst);rem.remove(bst);cur=val(S)
            return S
        oj=greedy(.5)
        # separate planning: each utility orders its own repairs by its own service with the other network assumed intact
        def own(I,a):
            S=[];rem=list(I);val=lambda X:value([d for d in I if d not in X],a);cur=val(S)
            while rem:
                b=max(rem,key=lambda i:((val(S+[i])-cur)/t[i],-t[i]));S.append(b);rem.remove(b);cur=val(S)
            return S
        os_=own(IP,1.)+own(IW,0.)
        spt=sorted(D,key=lambda i:t[i]);rnd=list(g.permutation(D))
        cost=dict(path=sched(o1),greedy=sched(oj),separate=sched(os_),shortest=sched(spt),random=float(np.mean([sched(list(g.permutation(D))) for _ in range(5)])))
        best=min((cost['path'],o1),(cost['greedy'],oj),key=lambda x:x[0]);c,o=best[0],list(best[1]);t1=time.time()
        while time.time()-t1<60:
            i,j=sorted(g.choice(len(o),2,replace=False)) if len(o)>1 else (0,0);p=list(o)
            if g.random()<.5: p[i],p[j]=p[j],p[i]
            else: p.insert(i,p.pop(j))
            cc=sched(p)
            if cc<c-1e-12: c,o=cc,p
            if len(o)<2: break
        cost['improved']=c
        real=[sched(o,{i:t[i]*1.5**g.uniform(-1,1) for i in D})/max(c,1e-12) for _ in range(20)]
        res.append(dict(pga=pga,seed=sd,damaged=len(D),power=len(IP),water=len(IW),service0=v0,lower=lb,**cost,real_max=max(real)))
        P(json.dumps(res[-1]))
    out['repair']=res
if mode=='start':
    # cyclic variant (assumption): every supply point needs water at its nearest junction
    import networkx as nx
    xy={};cur=''
    for ln in open(sys.path[0]+'/data/water/water.inp'):
        ln=ln.split(';')[0].strip()
        if ln.startswith('['): cur=ln;continue
        if cur=='[COORDINATES]' and ln: q=ln.split();xy[q[0]]=(float(q[1]),float(q[2]))
    o=json.load(open(sys.path[0]+'/data/power/power.json'))['_object'];E=json.loads(o['ext_grid']['_object']);G_=json.loads(o['ext_grid_geodata']['_object']);WJ=sorted({l[1] for l in N['pipe']}|{l[2] for l in N['pipe']})
    near={}
    for r,g in zip(E['data'],G_['data']):
        k='P_TF'+r[0][4:]+'EG';near[k]=min(WJ,key=lambda w:math.dist(xy[w],g))
    P('cooling water nodes',near)
    src=list(N['src'])
    def comps(edges,nodes):
        p={n:n for n in nodes}
        def f(x):
            while p[x]!=x: p[x]=p[p[x]];x=p[x]
            return x
        for a,b in edges: p[f(a)]=f(b)
        return {n:f(n) for n in nodes}
    PN={x for l in N['plink'] for x in l[1:3]}
    def run(F,start,up):
        F={COMP[i] for i in F};cp=comps([l[1:3] for l in N['plink'] if l[0] not in F],PN);cw=comps([l[1:3] for l in N['pipe'] if l[0] not in F],WJ)
        S={s for s in src if s not in F}; on=set(S) if up else {s for s in S if s in start}
        while True:
            live={cp[N['src'][s][0]] for s in on};wet={cw[N['pump'][p][0]] for p in N['pump'] if p not in F and cp[pm[p][0]] in live}
            new={s for s in S if s in start or cw[near[s]] in wet}
            if new==on: return on
            on=new
    P('intact: from full',len(run([],[],True)),'from dark without own start',len(run([],[],False)))
    for k in(0,1,2):
        bad=0;tot=0;al=set(range(256)) if k==0 else al
        for F in itertools.combinations(range(NC),k):
            tot+=1;full=run(F,[],True)
            if len(full)<sum(s not in {COMP[i] for i in F} for s in src): bad+=1
            for r in list(al):
                st=[src[i] for i in range(8) if r>>i&1]
                if len(run(F,st,False))<len(run(F,st,True)): al.discard(r)
        m=min((bin(r).count('1') for r in al),default=None)
        P('failures',k,'cases',tot,'supply points lost by the loop in',bad,'least number of self-starting supply points',m,[[src[i] for i in range(8) if r>>i&1] for r in al if bin(r).count('1')==m][:12]);out[k]=(tot,bad,m)
if mode=='protect':
    from multiprocessing import Pool
    def f(p): return p,1-value(p)
    prs=[[i] for i in range(NC)]+[list(p) for p in itertools.combinations(range(NC),2)]
    with Pool(4) as pool: L=pool.map(f,prs,chunksize=50)
    v=np.array([x for _,x in L[NC:]]);P('pairs',len(v),'no loss',int((v<1e-9).sum()),'above 5 percent',int((v>.05).sum()),'mean',v.mean(),'max',v.max());s1=np.array([x for _,x in L[:NC]]);P('single without loss',int((s1<1e-9).sum()))
    for th in (.07,.06,.05,.04,.03,.02):
        B=[p for p,x in L if x>th+1e-9]
        M=sp.lil_matrix((len(B),NC))
        for q,p in enumerate(B): M[q,p]=1
        r=milp(np.ones(NC),constraints=LinearConstraint(M.tocsr(),1,np.inf),integrality=np.ones(NC),bounds=Bounds(0,1));S=[i for i in range(NC) if r.x[i]>.5];P('loss at most',th,'protect',len(S),'bound',r.mip_dual_bound,nm(S));out[th]=nm(S)
    for th,k in ((.2,3),(.1,3),(.1,4),(.2,4),(.2,5)):
        cuts=[]
        while time.time()-T0<1700:
            M=sp.lil_matrix((max(len(cuts),1),NC))
            for q,p in enumerate(cuts): M[q,p]=1
            r=milp(np.ones(NC),constraints=LinearConstraint(M.tocsr(),1 if cuts else 0,np.inf),integrality=np.ones(NC),bounds=Bounds(0,1));S=[i for i in range(NC) if r.x[i]>.5]
            f_,b_,F=worst(k,.5,S)
            if 1-b_<=th+1e-6: P('k',k,'loss at most',th,'protect exactly',len(S),nm(S),'then worst',1-f_);break
            cuts.append(F)
        else: P('k',k,'loss',th,'unfinished: at least',len(S),'cuts',len(cuts))
json.dump(out,open('_'.join(['out']+sys.argv[1:])+'.json','w'))
