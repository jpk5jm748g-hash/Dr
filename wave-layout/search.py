"""Best layout of three devices with a common controller in the interaction model (energy.py), centres in a disc of radius Rs, spacing >= 26 m."""
import sys,time,numpy as np,energy as EN
from ebound import mec
Rs=float(sys.argv[1]);rg=np.random.default_rng(int(sys.argv[2]));t0=time.time();TM=float(sys.argv[3])*60
def P(x): return np.array([[0,0],[x[0],0],[x[1]*np.cos(x[2]),x[1]*np.sin(x[2])]])
def ok(x): p=P(x);return min(x[0],x[1],np.hypot(*(p[1]-p[2])))>=26 and mec(p[None])[0]<=Rs and 0<x[2]<np.pi
def rnd():
    while 1:
        x=np.array([rg.uniform(26,2*Rs),rg.uniform(26,2*Rs),rg.uniform(.05,np.pi)])
        if ok(x): return x
def ev(x,D,I): q=EN.energy(P(x),D,I);j=q.argmax();return q[j],D[j],I[j]
best=(-1,);S=[];n=0
def grid(): return rg.uniform(2e5,3.6e5,60),rg.uniform(1e5,4e5,60)
while time.time()-t0<TM*.35: x=rnd();S.append((ev(x,*grid()),x));n+=1
S.sort(key=lambda s:-s[0][0]);k=0
while time.time()-t0<TM and k<len(S):
    (e,D,I),x=S[k];k+=1;s=np.array([2.,2.,.08]);sd=1.
    for it in range(260):
        y=x+rg.normal(size=3)*s*sd
        if not ok(y):
            y=x+rg.normal(size=3)*s*sd*np.array([1,1,1])*rg.integers(0,2,3)
            if not ok(y): sd=max(sd*.97,1e-4);continue
        Dd=np.clip(D+rg.normal(size=12)*2e4*sd,5e4,1e6);Ii=np.clip(I+rg.normal(size=12)*3e4*sd,0,2e6);Dd[0],Ii[0]=D,I;q=ev(y,Dd,Ii)
        if q[0]>e: (e,D,I),x=q,y;sd=min(sd*1.5,1.5)
        else: sd=max(sd*.96,1e-4)
    if e>best[0]: best=(e,D,I,x);p=P(x);print('BEST site',Rs,'energy %.3f D %.0f I %.0f'%(e,D,I),'sides %.3f %.3f %.3f angle %.3f deg'%(x[0],x[1],np.hypot(*(p[1]-p[2])),np.degrees(x[2])),'circle %.3f'%mec(p[None])[0],'start',k,flush=True)
print('RESULT site',Rs,'random layouts',n,'refined',k,'best %.3f'%best[0],round(time.time()-t0),'s')
