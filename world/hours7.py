"""Theorem 79.45(iii): is there any added use of a changed home for which the events of one year are too many?"""
import numpy as np, json
rng=np.random.default_rng(7947)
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

p=174.9; share=.0445; out={}
for e in (.1,.2,.3):
    gs=X*g1(m,p,e); st=(gs*w).sum()/w.sum(); i0=np.arange(0,1200,5); rows=[]
    for sg in (.05,.1,.2,.3):
        r=[]
        for up in np.arange(0,.51,.05):
            nd=0; Z=np.sort(rng.normal(size=1500))
            for i in i0:
                y=X[i]*(1+up)*np.exp(sg*Z-sg**2/2); ph=B(y)-p*y; g=y*g1(mr(y),p,e); nd+=w[i]*max(0,ph.mean()-(ph+g).min())
            r.append(st/(st+nd/w[i0].sum()))
        rows.append(r); print(f"response {e}, spread {sg:.0%}: least share over added use from 0 to 50 percent {min(r):.1%} at {5*int(np.argmin(r))} percent; all: "+" ".join(f"{100*v:.1f}" for v in r))
    out[str(e)]=rows
print("events of one year: 4.45 percent of homes"); json.dump(out,open("results/hours7.json","w"))
