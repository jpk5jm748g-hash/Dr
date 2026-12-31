"""Theorem 79.40 with every hour of five years, and Theorem 79.43 with other estimates of what a child adds."""
import numpy as np, csv, json, datetime as D
from smp2026 import AUG,OCT,DEC
rng=np.random.default_rng(7945)
bands=[(4104,171),(5112,780),(6899,1740),(5239,1790),(983,428),(238,191)]
def pts(i,h,e):
    m=1000*e/h; lo,hi=[(0,100),(100,200),(200,300),(300,400),(400,500),(500,None)][i]; u=(np.arange(200)+.5)/200
    if hi is None: return lo-(m-lo)*np.log(1-u),h/200
    r=(m-lo)/(hi-lo); return lo+(hi-lo)*u**(1/r-1),h/200
X=np.concatenate([pts(i,h,e)[0] for i,(h,e) in enumerate(bands)]); w=np.concatenate([np.full(200,h/200) for h,e in bands])
m=np.where(X<=200,93.3,np.where(X<=400,187.9,280.6)); Q=(X*w).sum()
MG=np.array([93.3,187.9,280.6]); PG=np.array([(X*w)[m==g].sum()/Q for g in MG]); mb=PG@MG; sm=np.sqrt(PG@(MG-mb)**2)

def g1(m,c,e):
    F=lambda q: m**e*q**(1-e)/(1-e); return F(m)-F(c)-(m-c)
B=lambda x: np.where(x<=200,910+93.3*x,np.where(x<=400,1600+93.3*200+187.9*(x-200),7300+93.3*200+187.9*200+280.6*(x-400)))
mr=lambda x: np.where(x<=200,93.3,np.where(x<=400,187.9,280.6))

R=list(csv.reader(open("data/smp_land_2020_2025.csv")))[1:]
day=[D.date(int(r[0][:4]),int(r[0][4:6]),int(r[0][6:])) for r in R]; P=np.array([[float(x) for x in r[1:]] for r in R]); Y=np.array([d.year for d in day]); Mo=np.array([d.month for d in day]); wd=np.array([d.weekday() for d in day])
off={2020:68.87,2021:94.34,2022:196.65,2023:167.11,2024:128.39}
print("days",len(day),day[0],day[-1],"in order",all((b-a).days==1 for a,b in zip(day,day[1:])),"lowest",P.min(),"highest",P.max())
s=.413; dear=np.zeros(P.shape,bool); dear[:,9:21]=(wd<5)[:,None]; sea={"summer":(6,7,8),"winter":(11,12,1,2),"spring, autumn":(3,4,5,9,10)}; post={"summer":(188.8,107.0),"winter":(188.8,107.0),"spring, autumn":(140.7,94.1)}
def stat(k): # rows
    A=P[k]; m0=dear[k]; d1=A[m0]; d2=A[~m0]; d=d1.mean()-d2.mean(); tot=s*d1.var()+(1-s)*d2.var()+s*(1-s)*d*d; return d,tot,s*(1-s)*d*d/tot
def tt(J,po,tr,e): return sum(J[g,k]*(g1(MG[g],po[k],e)+(po[k]-tr[k])*((MG[g]/po[k])**e-1)) for g in range(3) for k in range(2))
J=np.outer(PG,[s,1-s]); out={"month":[],"year":{}}
def val(n,d,mo,e=.2):
    a,b=post[n]; cb=s*a+(1-s)*b; tr=(cb+(1-s)*d,cb-s*d); f=tt(J,(cb,cb),tr,e); return mo*Q*(tt(J,(a,b),tr,e)-f)/1e6, mo*Q*(tt(J,tr,tr,e)-f)/1e6
print("simple mean of the year against the published mean weighted with load")
for y in range(2020,2025): print(f"  {y}: {P[Y==y].mean():.1f}, published {off[y]}")
print("difference dear minus other hours, won; share of the hourly gain that the best two prices reach; tariff against one price in billion won a year")
tab={}
for y in list(range(2020,2025))+["2020 to 2024"]:
    ky=(Y==y) if y!="2020 to 2024" else (Y<2025); T=0;B2=0;L=[]
    for n,ms in sea.items():
        k=ky&np.isin(Mo,ms); d,tot,sh=stat(k); v,w2=val(n,d,len(ms)); e=post[n][0]-post[n][1]; T+=v;B2+=w2; L.append(f"{n} {d:.1f} (share {sh:.0%}, {'passes' if e<2*d else 'fails'}, {v:+.1f}, best two {w2:.1f})"); tab[(y,n)]=(d,v,w2)
    print(f"  {y}: "+"; ".join(L)+f"; together {T:+.1f}, best two {B2:.1f}"); out["year"][str(y)]=[T,B2]
print("month by month: difference, and does the tariff of the month pass e<2d?")
ok={"summer":[0,0],"winter":[0,0],"spring, autumn":[0,0]}
for y in range(2020,2026):
    for mth in range(1,13):
        k=(Y==y)&(Mo==mth)
        if k.sum()<25: continue
        n=next(a for a,b in sea.items() if mth in b); d=stat(k)[0]; e=post[n][0]-post[n][1]; ok[n][0]+=e<2*d; ok[n][1]+=1; out["month"].append([y,mth,d,e])
print("  months that pass:",{k:f"{a} of {b}" for k,(a,b) in ok.items()})
hp=np.array([[P[(Y<2025)&(wd<5)&np.isin(Mo,ms)].mean(0)] for ms in sea.values()])[:,0]; out["prof"]=hp.tolist()
# how good is one week for a season? error of d from one week against the season, all weeks
er=[]
for y in range(2020,2025):
    for n,ms in sea.items():
        k=np.where((Y==y)&np.isin(Mo,ms))[0]; d=stat(k)[0]
        for i in range(0,len(k)-7,7):
            w7=k[i:i+7]
            if w7[-1]-w7[0]==6: er.append((n,stat(w7)[0]-d))
for n in sea: v=np.array([x for m_,x in er if m_==n]); print(f"  one week instead of the season, {n}: error of d has the spread {v.std():.1f} won ({len(v)} weeks)")
for nm,W,n in (("August 2026",AUG,"summer"),("early October 2026",OCT,"spring, autumn"),("December 2026",DEC,"winter")):
    A=np.array([[np.nan if v is None else v for v in r] for r in W[2]],float); dy=(W[1]+np.arange(7))%7; q=np.zeros((24,7),bool); q[9:21]=dy<5; print(f"  {nm}: d={np.nanmean(A[q])-np.nanmean(A[~q]):.1f}")
print("children: share of homes that may have changed so that all gains are reached, by the added use and the spread")
p=174.9; gs=X*g1(m,p,.2); st=(gs*w).sum()/w.sum(); i0=np.arange(0,1200,6); out["thr"]=[]
for up in (.031,.06,.10):
    L=[]
    for sg in (.02,.05,.1,.2,.3):
        nd=0; Z=rng.normal(size=800)
        for i in i0:
            y=X[i]*(1+up)*np.exp(sg*Z-sg**2/2); ph=B(y)-p*y; g=y*g1(mr(y),p,.2); nd+=w[i]*max(0,ph.mean()-(ph+g).min())
        L.append(st/(st+nd/w[i0].sum()))
    out["thr"].append([up,*L]); print(f"  use up {up:.1%}: "+", ".join(f"{a:.0%}: {v:.1%}" for a,v in zip((.02,.05,.1,.2,.3),L)))
print("other distributions of use with the same bands: price that keeps the total, gain a year")
def redo(X,w,e=.2):
    m=mr(X); a,b=93.3,280.6
    for _ in range(100):
        c=(a+b)/2
        if ((X*(m/c)**e-X)*w).sum()>0: a=c
        else: b=c
    g=X*g1(m,c,e); return c,12*(g*w).sum()/1e6,g.min()
print("  as in the text",[round(v,2) for v in redo(X,w)])
tri=[];ww=[]
for (h,en),(lo,hi) in zip(bands,((0,100),(100,200),(200,300),(300,400),(400,500),(500,1100))):
    mean=1000*en/h; hi2=hi; u=(np.arange(400)+.5)/400; q=lo+(hi2-lo)*u; lam=0; a_,b_=-1.,1.
    for _ in range(200):
        lam=(a_+b_)/2; z=np.exp(lam*(q-mean)); 
        if (z*q).sum()/z.sum()<mean: a_=lam
        else: b_=lam
    z/=z.sum(); tri.append(q); ww.append(h*z)
print("  exponential within bands",[round(v,2) for v in redo(np.concatenate(tri),np.concatenate(ww))])
lg=np.exp(rng.normal(np.log(226)-.5*.5**2,.5,200000)); print("  lognormal, mean 226, spread 0.5",[round(v,2) for v in redo(lg,np.full(200000,22575/200000))])
json.dump(out,open("results/hours5.json","w"))
