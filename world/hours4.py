"""Hourly wholesale prices of 2026 and lives as counted: Theorems 79.40 and 79.46 with data."""
import numpy as np, json
from smp2026 import AUG,OCT,DEC
rng=np.random.default_rng(7944)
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

s=.413; J=np.outer(PG,[s,1-s]); out={}
print("(1) wholesale price, weekdays from nine to nine against all other hours")
be=.2/(PG@MG)
S={}
for nm,(d0,wd,T) in (("August",AUG),("early October",OCT),("December",DEC)):
    A=np.array([[np.nan if v is None else v for v in r] for r in T],float); assert A.shape==(24,7)
    day=(wd+np.arange(7))%7; dear=np.zeros((24,7),bool); dear[9:21]=day<5
    D=A[dear]; C=A[~dear]; D=D[~np.isnan(D)]; C=C[~np.isnan(C)]; d=D.mean()-C.mean()
    tot=s*D.var()+(1-s)*C.var()+s*(1-s)*d*d; S[nm]=dict(d=d,D=D.mean(),C=C.mean(),tot=tot,btw=s*(1-s)*d*d,n=int((~np.isnan(A)).sum()))
    print(f"  {nm} (week from {d0}, {S[nm]['n']} of 168 hours): dear {D.mean():.1f}, other {C.mean():.1f}, difference {d:.1f}, twice {2*d:.1f}; variance over hours {tot:.0f}, of it between the two kinds {S[nm]['btw']/tot:.0%}")
    out[nm]=dict(work=[None if np.isnan(v) else float(v) for v in np.array([np.nanmean(r[day<5]) if (~np.isnan(r[day<5])).any() else np.nan for r in A])],**S[nm])
def tot2(J,post,true,e): return sum(J[g,k]*(g1(MG[g],post[k],e)+(post[k]-true[k])*((MG[g]/post[k])**e-1)) for g in range(3) for k in range(2))
print("(2) the household tariff against one price, cost = wholesale price + a constant that gives the same mean; billion won a year if the week stands for its season")
for e in (.1,.2,.3):
    for nm,mo,a,b in (("August",3.5,188.8,107.0),("December",3.5,188.8,107.0),("early October",5,140.7,94.1)):
        cb=s*a+(1-s)*b; d=S[nm]["d"]; tr=(cb+(1-s)*d,cb-s*d); f=tot2(J,(cb,cb),tr,e); v=mo*Q*(tot2(J,(a,b),tr,e)-f)/1e6; w2=mo*Q*(tot2(J,tr,tr,e)-f)/1e6
        k=.5*e/(PG@MG)*Q*mo/1e6; hr=k*S[nm]["tot"]
        print(f"  response {e}, {nm}: tariff {v:+.1f}, best two prices {w2:.1f}, price of every hour about {hr:.1f} (straight demand; best two prices then {k*S[nm]['btw']:.1f})")
        if e==.2: out[nm].update(tariff=v,best2=w2,hour=hr,best2s=k*S[nm]["btw"],post=a-b)
print("(3) lives as counted")
p=174.9; use={1:230,2:289,3:298,4:307}; phi=lambda y: float(B(np.array(float(y)))-p*y)
print("  margin at p =",p,{k:round(phi(v)) for k,v in use.items()})
H=23246; ev=dict(births=254.5,marriages=240.37,divorces_two_homes=2*88.157,deaths=363.4); sh=sum(ev.values())/H
print("  events per household a year:",{k:f"{v/H:.2%}" for k,v in ev.items()},f"all {sh:.2%}")
print(f"  two singles who marry: records added {2*phi(230):.0f}, old tariff for two {phi(289):.0f}, supplier short by {phi(289)-2*phi(230):.0f} won a month; all marriages of a year {240.37e3*12*(phi(289)-2*phi(230))/1e9:.1f} billion won a year")
print(f"  a child as second to third person: use {298/289-1:+.1%}, third to fourth {307/298-1:+.1%}; margin {phi(298)-phi(289):+.0f} and {phi(307)-phi(298):+.0f}")
gs=X*g1(m,p,.2); st=(gs*w).sum()/w.sum(); thr=[]
i0=np.arange(0,1200,6)
for sg in (.01,.02,.03,.05,.075,.1,.15,.2,.25,.3):
    r=[]
    for up in (.031,.2):
        nd=0; Z=rng.normal(size=600)
        for i in i0:
            y=X[i]*(1+up)*np.exp(sg*Z-sg**2/2); ph=B(y)-p*y; g=y*g1(mr(y),p,.2); nd+=w[i]*max(0,ph.mean()-(ph+g).min())
        nd/=w[i0].sum(); r.append(st/(st+nd))
    thr.append((sg,*r)); print(f"  spread {sg:.1%}: all gains reached if at most {r[0]:.1%} have changed (use up 3.1 percent), {r[1]:.1%} (up 20 percent)")
out["life"]=dict(thr=thr,share=sh,ev={k:v/H for k,v in ev.items()},phi={k:phi(v) for k,v in use.items()},st=float(st))
xs=np.arange(5,701,5.); out["phi"]=[xs.tolist(),(B(xs)-p*xs).tolist()]
ded=lambda x: np.where(x<=200,np.minimum(4000,np.maximum(B(x)-1000,0)),0)
out["plan3"]=[xs.tolist(),(B(xs)-ded(xs)-125.5*xs).tolist(),(xs*g1(mr(xs),125.5,.2)).tolist(),(xs*g1(mr(xs),p,.2)).tolist()]
ps=np.linspace(95,280,120); out["agg"]=[ps.tolist()]+[[float(100*((X*(m/q)**e-X)*w).sum()/(X*w).sum()) for q in ps] for e in (.1,.2,.3)]
json.dump(out,open("results/hours4.json","w"))
