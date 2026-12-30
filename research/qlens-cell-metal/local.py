"""Field strength at screws, gas holes, coil feed and outside of the cell, for several beam waists (total trial field; beam amplitude 1 on the axis)."""
import json,sys,numpy as np, certm as m
kw=json.loads(sys.argv[1]); c,res=m.run(kw,1); r0=res[-1]; print(json.dumps(dict(SUM=1,w=kw.get('w',15.),plasma=kw.get('plasma',True),s=c.s,T=r0['T'],W=r0['W'],bound=r0['bound_with_rounding'],metalH2=r0['metalH2'])))
R={'holes (30-36, |z|<5)':(30,36.5,0,5),'ring 44-62':(44,62,0,5),'ring all':(35.31,62,0,5),'slit':(48,50,5,10.13),'window rim 44-48':(44,48,5,10.13),'outside 62-67':(62,67,0,15),'corner 62-67, z 15-19':(62,67,15,19),'behind flange 42-62, z 15-19':(42,62,15,19)}
for n,(a,b,u,v) in R.items():
    vol=eE=eH=mE=mH=0.
    for i in range(c.nr):
        for j in range(c.nz):
            r=(c.re[i]+c.re[i+1])/2; z=(c.ze[j]+c.ze[j+1])/2
            if a<r<b and u<z<v and not c.pec(i,j):
                rm,zm,rr,zz,hr,hz,W=c.geo(i,j); E,C=c.ops(i,j); f=c.halves(i,j,E,C); W=W.ravel()
                dE=[4*sum(abs(f[s][q])**2 for q in range(3)) for s in (0,1)]; dH=[4*sum(abs(f[s][q])**2 for q in range(3,6)) for s in (0,1)]   # upper bound of |field|^2 over phi
                eE+=np.pi*sum(np.sum(W*x) for x in dE); eH+=np.pi*sum(np.sum(W*x) for x in dH); vol+=4*np.pi*W.sum(); mE=max(mE,dE[0].max(),dE[1].max()); mH=max(mH,dH[0].max(),dH[1].max())
    print(json.dumps(dict(region=n,meanE2=2*eE/vol,meanH2=2*eH/vol,maxE2=mE,maxH2=mH,volume=vol)),flush=True)
