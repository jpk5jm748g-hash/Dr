"""Theorem 79.43: price lists by the hour. What they bring in each year, and a search for counterexamples."""
import io,contextlib
b_=io.StringIO()
with contextlib.redirect_stdout(b_): exec(open("hours8.py").read())
rng=np.random.default_rng(7943); RL=dist("homes",100,Rk+Re)[0]
print("(A) price list by the hour p+l*c with the total use of each season kept, against one price per season; billion won a year; response 0.2 at each hour")
def chance(sg=.02):
    Cp=np.zeros(P.shape)
    for y in YR:
        i=np.where(Y==y)[0]; w=np.where(np.isnan(W[i]),0,W[i]); T_=np.argsort(-w.max(1))[:200]; cnt=np.zeros(w.size)
        for _ in range(8): a=(np.exp(sg*rng.standard_normal((500,200,1))+.005*rng.standard_normal((500,200,24)))*w[T_][None]).reshape(500,-1).argmax(1); np.add.at(cnt,T_[a//24]*24+a%24,1)
        Cp[i]=K[y]*(cnt/cnt.sum()).reshape(-1,24)
    return Cp
def hourly(c,k,mo,l,e,cap=None):
    x=UA[k]; x=x/x.sum(); cc=c[k]; n_=[n for n in sea if mo in [len(sea[n])] and True][0]
    return x,cc
def gain(c,y,l,e=.2,two=False):
    t=0
    for n,ms in sea.items():
        k=(Y==y)&np.isin(Mo,ms); x=UA[k]/UA[k].sum(); cc=c[k]; s=S[n]; q=s*post[n][0]+(1-s)*post[n][1]; dv=cc-(x*cc).sum()
        if two: d_=(dv[dear[k]]*x[dear[k]]).sum()/x[dear[k]].sum()-(dv[~dear[k]]*x[~dear[k]]).sum()/x[~dear[k]].sum(); sh=x[dear[k]].sum(); dv2=np.where(dear[k],(1-sh)*d_,-sh*d_)
        else: dv2=dv
        lo,hi=-q,q*3
        for _ in range(80):
            p=(lo+hi)/2; h=np.maximum(q+p+l*dv2,1e-3); z=x*(q/h)**e
            if z.sum()>1: lo=p
            else: hi=p
        V=q*x*((z/x)**(1-1/e)-1)/(1-1/e); t+=len(ms)*Q*(V.sum()-((z-x)*(q+dv)).sum())/1e6
    return t
F=P; R1=P+chance(); R2=P+capy(100,K)
for nm,c in (("fuel alone",F),("fuel and readiness by chance",R1),("fuel and readiness, 100 hours",R2)):
    for l in (.1,.25,.5,1): print(f"  {nm}, l={l}: "+" ".join(f"{gain(c,y,l):.1f}" for y in YR)+f" | two prices at the class means, l={l}: "+" ".join(f"{gain(c,y,l,two=True):.1f}" for y in YR))
print("(B) counterexamples")
bad=0;n0=0;fail=0
for _ in range(30000):
    k=int(rng.integers(2,6)); q,c=rng.uniform(0,5,(2,k)); h=rng.uniform(0,5,k) if rng.random()<.5 else q+rng.uniform(1.01,2)*(c-q); a=h-q; b=h-c; A,B,C_=a@a,b@b,a@b
    d=-(a+b) if C_>=0 else -((A*B+C_*C_)*a-2*A*C_*b); n0+=1; fail+=not(a@d<0 and b@d<0)
print(f"  lists off the way: a harmful taste found in {n0-fail} of {n0}")
m=0;viol=0
for _ in range(4000):
    k=int(rng.integers(2,5)); n=int(rng.integers(1,6)); c=rng.uniform(0,5,k); q=rng.uniform(1,4); l=rng.uniform(.05,1); Xs=[rng.integers(0,4,(14,k)) for _ in range(n)]; vs=[rng.normal(0,3,14)+x@rng.uniform(1,4,k) for x in Xs]
    f=lambda h:[int(np.argmax(v-x@h)) for x,v in zip(Xs,vs)]; o=f(np.full(k,q)); T0=sum(x[i].sum() for x,i in zip(Xs,o))
    for p in np.linspace(-6,6,121):
        a=f(p+l*c)
        if sum(x[i].sum() for x,i in zip(Xs,a))==T0:
            m+=1; viol+=sum(v[i]-c@x[i] for x,v,i in zip(Xs,vs,a))<sum(v[i]-c@x[i] for x,v,i in zip(Xs,vs,o))-1e-9
print(f"  total kept: {viol} violations in {m} cases")
