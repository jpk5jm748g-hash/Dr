"""Theorem 79.40 with every hour from 2020 to 2026 and with what the highest load costs."""
import numpy as np, csv, json, datetime as D
rng=np.random.default_rng(7946)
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


def read(f): r=list(csv.reader(open(f)))[1:]; return [x[0] for x in r],np.array([[float(v) for v in x[1:]] for x in r])
k1,P=read("data/smp_land_2020_2026.csv"); k2,W=read("data/load_2020_2026.csv"); assert k1==k2
day=[D.date(int(k[:4]),int(k[4:6]),int(k[6:])) for k in k1]; Y=np.array([d.year for d in day]); Mo=np.array([d.month for d in day]); wd=np.array([d.weekday() for d in day]); print(len(day),"days",day[0],day[-1])
J_=json.load(open("data/kpx_months_holidays.json")); hol=np.array([k in J_["holidays"] for k in k1])
off={2020:68.52,2021:93.98,2022:196.04,2023:167.0,2024:128.33,2025:112.73}
print("(1) means weighted with load against the published ones"); 
for y,v in off.items(): i=Y==y; print(f"  {y}: simple {P[i].mean():.2f}, weighted {(P[i]*W[i]).sum()/W[i].sum():.2f}, published {v}")
er=[(P[(Y==int(k[:4]))&(Mo==int(k[4:]))]*W[(Y==int(k[:4]))&(Mo==int(k[4:]))]).sum()/W[(Y==int(k[:4]))&(Mo==int(k[4:]))].sum()/v-1 for k,v in J_["months"].items() if v and k<="202611"]
print(f"  {len(er)} months from January 2025: mean difference {100*np.mean(er):.2f} percent, greatest {100*np.max(np.abs(er)):.2f}")
s=.413; J=np.outer(PG,[s,1-s]); sea={"summer":(6,7,8),"winter":(11,12,1,2),"spring, autumn":(3,4,5,9,10)}; post={"summer":(188.8,107.0),"winter":(188.8,107.0),"spring, autumn":(140.7,94.1)}
dear=np.zeros(P.shape,bool); dear[:,9:21]=(wd<5)[:,None]; dh=dear&~hol[:,None]
def dif(A,k,q=dear): return A[k][q[k]].mean()-A[k][~q[k]].mean()
def tt(po,tr,e): return sum(J[g,k]*(g1(MG[g],po[k],e)+(po[k]-tr[k])*((MG[g]/po[k])**e-1)) for g in range(3) for k in range(2))
def val(n,d,mo,e=.2): a,b=post[n]; cb=s*a+(1-s)*b; tr=(cb+(1-s)*d,cb-s*d); f=tt((cb,cb),tr,e); return mo*Q*(tt((a,b),tr,e)-f)/1e6, mo*Q*(tt(tr,tr,e)-f)/1e6
# cost of the highest load
pk={y:W[Y==y].max() for y in range(2020,2027)}; Kg=8.2274e12/(pk[2024]*1000); Kt=2*12*667.61
print("(2) highest load by year, GW:",{y:round(v/1000,1) for y,v in pk.items()}); print(f"  capacity payments of 2024: 8.2274 trillion won, {Kg:,.0f} won for each kW of the highest load; use of the transmission grid, both sides, {Kt:,.0f} won for each kW and year")
def cap(N,K):
    C=np.zeros(P.shape)
    for y in range(2020,2027):
        i=np.where(Y==y)[0]; w_=W[i].ravel(); o=np.argsort(-w_)[:N]; c=np.zeros(w_.size); c[o]=K/N; C[i]=c.reshape(-1,24)
    return C
out={"en":{},"tot":{},"month":[],"rows":[]}
print("(3) where the highest hours fall, share of the N highest hours of the year, mean over 2020 to 2026")
for N in (50,100,200,400):
    C=cap(N,1.0); print(f"  N={N}: "+", ".join(f"{n} dear {np.mean([C[(Y==y)&np.isin(Mo,ms)][dear[(Y==y)&np.isin(Mo,ms)]].sum() for y in range(2020,2027)]):.0%}, other hours {np.mean([C[(Y==y)&np.isin(Mo,ms)][~dear[(Y==y)&np.isin(Mo,ms)]].sum() for y in range(2020,2027)]):.0%}" for n,ms in sea.items()))
print("(4) difference dear minus other hours, won per kWh: energy alone / with capacity payments (N=100) / with the grid as well; tariff against one price, billion won a year")
C1=cap(100,Kg); C2=cap(100,Kg+Kt); T={}
for y in list(range(2020,2027))+["all"]:
    ky=(Y==y) if y!="all" else np.ones(Y.size,bool); L=[]; S0=S1=S2=B0=B1=0
    for n,ms in sea.items():
        k=ky&np.isin(Mo,ms); d0,d1,d2=dif(P,k),dif(P+C1,k),dif(P+C2,k); v0,b0=val(n,d0,len(ms)); v1,b1=val(n,d1,len(ms)); v2,b2=val(n,d2,len(ms)); S0+=v0;S1+=v1;S2+=v2;B0+=b0;B1+=b1; e=post[n][0]-post[n][1]
        L.append(f"{n} {d0:.1f} / {d1:.1f} / {d2:.1f} [{'passes' if e<2*d0 else 'fails'}, {'passes' if e<2*d1 else 'fails'}] {v0:+.1f}, {v1:+.1f}"); T[(y,n)]=(d0,d1,d2,v0,v1)
    print(f"  {y}: "+"; ".join(L)+f"; year {S0:+.1f}, with capacity {S1:+.1f}, with grid {S2:+.1f}; best two prices {B0:.1f}, {B1:.1f}"); out["rows"].append([str(y),S0,S1,S2,B0,B1]+[T[(y,n)][j] for n in sea for j in (0,1)])
print("  number of the highest hours and the result of all years together")
for N in (50,100,200,400):
    C=cap(N,Kg); print(f"  N={N}: "+"; ".join(f"{n} {dif(P+C,np.isin(Mo,ms)):.1f}" for n,ms in sea.items())+f"; year {sum(val(n,dif(P+C,np.isin(Mo,ms)),len(ms))[0] for n,ms in sea.items()):+.1f}")
print("  public holidays counted as other hours, 2022 to 2026, energy: "+"; ".join(f"{n} {dif(P,(Y>=2022)&np.isin(Mo,ms)):.1f} -> {dif(P,(Y>=2022)&np.isin(Mo,ms),dh):.1f}" for n,ms in sea.items()))
print("  response 0.1 and 0.3, all years, with capacity:",[round(sum(val(n,dif(P+C1,np.isin(Mo,ms)),len(ms),e)[0] for n,ms in sea.items()),1) for e in (.1,.3)])
print("  last three years together, energy / with capacity: "+"; ".join(f"{n} {dif(P,(Y>=2024)&np.isin(Mo,ms)):.1f} / {dif(P+C1,(Y>=2024)&np.isin(Mo,ms)):.1f}" for n,ms in sea.items()))
ok={n:[0,0] for n in sea}
for y in range(2020,2027):
    for mth in range(1,13):
        k=(Y==y)&(Mo==mth); n=next(a for a,b in sea.items() if mth in b); d=dif(P,k); e=post[n][0]-post[n][1]; ok[n][0]+=e<2*d; ok[n][1]+=1; out["month"].append([y,mth,d,e])
print("  months that pass, energy alone:",{k:f"{a} of {b}" for k,(a,b) in ok.items()})
# what each household hour costs: hours of the day in which a price above the mean is right
print("(5) best two prices of 2024 to 2026 with capacity, same mean as now: "+"; ".join(f"{n} {s*post[n][0]+(1-s)*post[n][1]+(1-s)*d:.0f} and {s*post[n][0]+(1-s)*post[n][1]-s*d:.0f} (now {post[n][0]} and {post[n][1]})" for n,ms in sea.items() for d in [dif(P+C1,(Y>=2024)&np.isin(Mo,ms))]))
# other windows: which twelve hours should be dear?
for n,ms in sea.items():
    k=(Y>=2024)&np.isin(Mo,ms); A=(P+C1)[k]; w5=wd[k]<5; r=[]
    for a in range(0,24):
        h=[(a+j)%24 for j in range(12)]; q=np.zeros(A.shape,bool); q[np.ix_(w5,h)]=True; r.append(A[q].mean()-A[~q].mean())
    a=int(np.argmax(r)); print(f"  {n}: twelve hours from {a} o'clock give the greatest difference, {r[a]:.1f} against {r[9]:.1f} from nine")
hp=[[float(v) for v in (P)[(Y>=2024)&(wd<5)&np.isin(Mo,ms)].mean(0)] for ms in sea.values()]; hc=[[float(v) for v in (P+C1)[(Y>=2024)&(wd<5)&np.isin(Mo,ms)].mean(0)] for ms in sea.values()]; out["prof"]=hp; out["profc"]=hc
json.dump(out,open("results/hours6.json","w"))
