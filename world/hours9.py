"""Theorems 79.44 to 79.48: what holds for any tastes, any rule for the highest load, any mixture of homes; rewards that add up."""
import io,contextlib,json,os,time
import numpy as np
b_=io.StringIO()
with contextlib.redirect_stdout(b_): exec(open("hours8.py").read())
rng=np.random.default_rng(7944); print("(A) every rule in which a busier hour never pays less is a mixture of 'the N busiest hours'; advantage of the tariff, billion won a year")
RL=dist("homes",100,Rk+Re)[0]; G0=[1,2,3,5,8,10,15,20,30,50,75,100,150,200,300,400,600,800,1000,1300,1600,2000,2500,3000,4000,5000,6500,8000]
def adv_(A,q,ex=None): return year(A,q,ex=ex)[1]
tab={}
for N in G0:
    Cn=capy(N,K); tab[N]=[[adv_(P+Cn,Y==y) for y in YR]+[adv_(P+Cn,A0)],[adv_(P+Cn,Y==y,RL) for y in YR]+[adv_(P+Cn,A0,RL)]]
    if N in (1,2,5,10,20,50,100,200,400,600,1000,2000,4000): print(f"  N={N}: readiness "+" ".join(f"{v:+.1f}" for v in tab[N][0])+" | with lines "+" ".join(f"{v:+.1f}" for v in tab[N][1]))
for j,nm in enumerate(("readiness","with lines")):
    r=[]
    for i in range(8):
        ok=[]
        for N in G0:
            if tab[N][j][i]<=0: break
            ok.append(N)
        r.append(ok[-1] if ok else 0)
    print(f"  {nm}: positive for every N tried up to:",dict(zip([str(y) for y in YR]+["all"],r)))
print("(B) hours by the chance that they are the busiest of the year; each day's load moved by a common normal error, each hour by 0.5 percent more; 4000 draws a year")
for sg in (0,.01,.02,.04,.06):
    Cp=np.zeros(P.shape); cell={n:[0,0] for n in sea}
    for y in YR:
        i=np.where(Y==y)[0]; w=np.where(np.isnan(W[i]),0,W[i]); cnt=np.zeros(w.size)
        T_=np.argsort(-w.max(1))[:200]
        if sg==0: cnt[np.argmax(w)]=1
        else:
            for _ in range(4000//500):
                e=np.exp(sg*rng.standard_normal((500,len(T_),1))+.005*rng.standard_normal((500,len(T_),24)))*w[T_][None]; a=e.reshape(500,-1).argmax(1); np.add.at(cnt,T_[a//24]*24+a%24,1)
        cnt/=cnt.sum(); q=cnt.reshape(-1,24); Cp[i]=K[y]*q
        for n,ms in sea.items(): z=np.isin(Mo[i],ms); cell[n][0]+=q[z][dear[i][z]].sum()/7; cell[n][1]+=q[z][~dear[i][z]].sum()/7
    r=[adv_(P+Cp,Y==y) for y in YR]; rl=[adv_(P+Cp,Y==y,RL) for y in YR]; z=year(P+Cp,A0)
    print(f"  error {sg:.0%}: dear, other: "+", ".join(f"{n} {a:.3f} {b:.3f}" for n,(a,b) in cell.items())+f"; d {fm(z[0])}; all {z[1]:+.1f}; years "+" ".join(f"{v:+.1f}" for v in r)+" | with lines "+" ".join(f"{v:+.1f}" for v in rl))
print("(C) posted difference e, true difference d: part of the way e/d; for e/d at most 1 the gain needs no assumption on tastes")
for n in sea:
    e_=post[n][0]-post[n][1]; d1=[T[y][2][n] for y in YR]; print(f"  {n}: e {e_:.1f}; d by year, readiness "+" ".join(f"{x:.1f}" for x in d1)+f"; years with e<=d: {sum(e_<=x for x in d1)}; with lines {sum(e_<=x+RL[n] for x in d1)}; least d {min(d1):.1f}, with lines {min(d1)+RL[n]:.1f}")
def caut(D,A,q,ex=None,e=.2):
    t=0
    for n,ms in sea.items():
        d=dw(A,q&np.isin(Mo,ms))+(ex or {}).get(n,0); s=S[n]; a,b=post[n]; cb=s*a+(1-s)*b; po=(cb+(1-s)*D[n],cb-s*D[n]); tr=(cb+(1-s)*d,cb-s*d); J=np.outer(PG,[s,1-s])
        tt=lambda po: sum(J[g,k]*(g1(MG[g],po[k],e)+(po[k]-tr[k])*((MG[g]/po[k])**e-1)) for g in range(3) for k in range(2)); t+=len(ms)*Q*(tt(po)-tt((cb,cb)))/1e6
    return t
Dm={n:min(T[y][2][n] for y in YR) for n in sea}
print("  tariff with the least difference of the seven years:",{n:round(v,1) for n,v in Dm.items()},"prices",{n:(round(S[n]*post[n][0]+(1-S[n])*post[n][1]+(1-S[n])*Dm[n],1),round(S[n]*post[n][0]+(1-S[n])*post[n][1]-S[n]*Dm[n],1)) for n in sea},"gain by year",[round(float(caut(Dm,P+C,Y==y)),1) for y in YR],"with lines",[round(float(caut(Dm,P+C,Y==y,RL)),1) for y in YR])
Du={"summer":post["summer"][0]-post["summer"][1],"winter":Dm["winter"],"spring, autumn":Dm["spring, autumn"]}; print("  summer as posted, others least:",[round(float(caut(Du,P+C,Y==y)),1) for y in YR],"with lines",[round(float(caut(Du,P+C,Y==y,RL)),1) for y in YR])
print("(D) after the reform: load of homes moved by the tariff (15 percent of all load in the mean), 100 highest hours")
hs=.15*np.nanmean(W)*UA/UA.mean(); z=np.ones(P.shape)
for n,ms in sea.items():
    a,b=post[n]; cb=S[n]*a+(1-S[n])*b; k=np.isin(Mo,ms); z[k]=np.where(dear[k],(cb/a)**.2,(cb/b)**.2)
W2=W+hs*(z-1); C2=capy(100,{y:K[y] for y in YR},W2); r=year(P+C2,A0); print(f"  highest load of the years changes by "+" ".join(f"{(W2[Y==y].max()/W[Y==y].max()-1)*100:+.2f}%" for y in YR)+f"; d {fm(r[0])}; all {r[1]:+.1f}; years "+" ".join(f"{adv_(P+C2,Y==y):+.1f}" for y in YR))
print("(E) branch offices one by one: advantage of the tariff for a home with the use of that office, straight demand, in 0.5 beta X times won^2")
for y in (2020,2021,2022):
    B=json.load(open(f"results/branch_{y}.json"))
    # national means fix q and the level of cost, so that the measure is linear in the use of the office
    res=[]
    for ex in (None,RL):
        nat={}
        for n in sea:
            t=np.sum([np.array(b[n])*b["use"]/sum(sum(b[m][:2]) for m in sea) for b in B],0); D_=t[4]/t[0]-t[5]/t[1]+(ex or {}).get(n,0); s=t[0]/(t[0]+t[1]); nat[n]=(s,t[4]/t[0],t[5]/t[1],D_)
        g=[]
        for b in B:
            tot=0; us_=0
            for n in sea:
                s,ma,mb_,D_=nat[n]; e=post[n][0]-post[n][1]; x=b[n]; q=0; h=((1-s)*e,-s*e); lv=s*ma+(1-s)*mb_; add=((1-s)*(ex or {}).get(n,0),-s*(ex or {}).get(n,0))
                for k in (0,1): u=x[k]; cu=x[4+k]-lv*u+add[k]*u; tot+=2*h[k]*cu-h[k]**2*u; us_+=u # (q-c)^2-(h-c)^2=2hc-h^2 with q=0
            g.append(tot/us_)
        res.append(np.array(g))
    sh=np.array([sum(b[n][0] for n in sea)/sum(sum(b[n][:2]) for n in sea) for b in B]); us3=np.array([b["use"] for b in B]); gr=np.array([b["m1"]/b["m0"] for b in B])
    c_=np.corrcoef(np.log(np.clip(gr,.2,20)),sh)[0,1]
    print(f"  {y}: {len(B)} offices; share in dear hours: least {sh.min():.3f}, 5% {np.quantile(sh,.05):.3f}, median {np.median(sh):.3f}, 95% {np.quantile(sh,.95):.3f}, greatest {sh.max():.3f}; correlation with growth of meters {c_:+.2f}")
    for nm,g in zip(("readiness","with lines"),res): print(f"     {nm}: gains in {np.sum(g>0)} of {len(g)}; least {g.min():.0f}, 5% {np.quantile(g,.05):.0f}, median {np.median(g):.0f}; mean weighted {np.average(g,weights=us3):.0f}; if the unmeasured half were like the worst office {(.5*np.average(g,weights=us3)+.5*g.min()):.0f}")
print("(F) red team, Theorem 79.44: any choices from finite lists, any worths")
bad=[0]*5; n_=0
for _ in range(40000):
    k=int(rng.integers(1,6)); m=int(rng.integers(2,30)); X=rng.uniform(0,4,(m,k)); v=rng.normal(0,6,m)+X@rng.uniform(0,4,k); q=rng.uniform(0,5,k); c=rng.uniform(0,5,k); lam=rng.uniform(.01,1); h=q+lam*(c-q)
    x=X[np.argmax(v-X@q)]; ix_=np.argmax(v-X@q); iy=np.argmax(v-X@h); y_=X[iy]; g=v[iy]-v[ix_]-c@(y_-x); n_+=1
    bad[0]+=g<(h-c)@(y_-x)-1e-9; bad[1]+=g>(q-c)@(y_-x)+1e-9; bad[2]+=g<-(1-lam)/lam*((h-q)@(y_-x))-1e-9; bad[3]+=g<-1e-9
    l2=rng.uniform(lam,1); h2=q+l2*(c-q); i2=np.argmax(v-X@h2); bad[4]+=(v[i2]-c@X[i2])<(v[iy]-c@y_)-1e-9
print("  violations of the lower bound, upper bound, part of the way, sign, monotone in the part:",bad,"of",n_)
b2=0; ov=0
for _ in range(3000):
    k=int(rng.integers(2,6)); n=int(rng.integers(1,6)); L=rng.uniform(0,5,(7,k)); pr=rng.dirichlet(np.ones(7)); kap=rng.uniform(.1,6); cf=rng.uniform(0,2,k)
    Xs=[rng.uniform(0,4,(12,k)) for _ in range(n)]; vs=[rng.normal(0,4,12)+x@rng.uniform(0,4,k) for x in Xs]
    Cf=lambda Z: cf@Z+kap*(pr*(L+Z).max(1)).sum()
    q=rng.uniform(0,4,k); ch=lambda p: [int(np.argmax(v-x@p)) for x,v in zip(Xs,vs)]; o=ch(q); X0=sum(x[i] for x,i in zip(Xs,o)); lam=rng.uniform(.05,1)
    p=q.copy()
    for _ in range(60): # look for a list that is part of the way to the marginal cost at its own use
        a=ch(p); Z=sum(x[i] for x,i in zip(Xs,a)); mc=cf+kap*np.array([(pr*((L+Z).argmax(1)==j)).sum() for j in range(k)]); pn=q+lam*(mc-q)
        if np.allclose(pn,p): break
        p=pn
    else: continue
    ov+=1; W_=lambda a: sum(v[i] for v,i in zip(vs,a))-Cf(sum(x[i] for x,i in zip(Xs,a))); b2+=W_(a)<W_(o)-1e-9
print(f"  with the cost of the highest load inside: {b2} violations in {ov} cases in which such a list was found")
print("(G) rewards")
bb=0
for _ in range(20000):
    al=rng.uniform(.02,1); l=rng.uniform(1,4); T_=int(rng.integers(1,60)); y_=rng.normal(0,2,T_)+rng.uniform(-1,1); r=rng.normal(); r0=r; f=sfall=0
    for v in y_: d=v-r; f+=d if d>=0 else l*d; sfall+=max(0,-d); r+=al*d
    bb+=abs(f-((r-r0)/al-(l-1)*sfall))>1e-8*max(1,abs(f))
print("  what is felt adds up to (r_end-r_start)/a-(l-1)(shortfalls): violations",bb,"of 20000")
def Vk(P_,e,a,dl,N,reset):
    V=np.zeros(N+1); V[N]=P_
    for _ in range(20000):
        U=V.copy()
        for n in range(N-1,-1,-1): V[n]=max(0,-e+dl*(a*V[n+1]+(1-a)*(V[0] if reset else V[n])))
        if np.abs(U-V).max()<1e-12: break
    return V
wr=0
for _ in range(400):
    a=rng.uniform(.5,.99); dl=rng.uniform(.8,.995); N=int(rng.integers(1,9)); e=rng.uniform(.2,2); rho=dl*a/(1-dl*(1-a)); PK=e/(dl*a)*sum(rho**-j for j in range(N)); PR=e/(dl*a)*sum((dl*a)**-j for j in range(N))
    for pz,rs in ((PK,False),(PR,True)): wr+=not(Vk(pz*1.01,e,a,dl,N,rs)[0]>0 and Vk(pz*.99,e,a,dl,N,rs)[0]<1e-9)
    wr+=PK>PR+1e-9
print("  least prizes against best choices found by repeated improvement: violations",wr,"of 1200")
for a in (.95,.9,.8):
    for N in (30,100): dl=.9998; rho=dl*a/(1-dl*(1-a)); print(f"  success {a}, {N} days, 0.9998 a day: each day {N/(dl*a):.1f}, kept {sum(rho**-j for j in range(N))/(dl*a):.1f}, starting again {sum((dl*a)**-j for j in range(N))/(dl*a):.1f} times the effort of a day")
