"""Energy density |E|^2+|H|^2 (total trial field, units of the beam with cross norm |W|/2) in the places of screws, gas holes and coil feed; both halves of the cell."""
import json,sys,numpy as np, certm as m
kw=json.loads(sys.argv[1]); c,res=m.run(kw,2); print('W',res[-1]['W'])
R={'feed: ring behind coil':(44,62,0,2),'ring, |z| 2-3.27':(35.31,62,2,3.27),'ring, |z| 3.27-5':(35.31,62,3.27,5),'ring inner part':(30,32.69,0,5),'ring 35-40':(35.31,40,0,5),'outside, r 62-67':(62,67,0,15),'outside, r 67-79':(67,79,0,15),'behind flange, z 15-19':(42,62,15,19),'slit window-flange':(48,50,5,10.13),'window rim':(42,48,5,10.13)}
for n,(a,b,u,v) in R.items():
    vol=en=0.;mx=0.
    for i in range(c.nr):
        for j in range(c.nz):
            r=(c.re[i]+c.re[i+1])/2; z=(c.ze[j]+c.ze[j+1])/2
            if a<r<b and u<z<v and not c.pec(i,j):
                rm,zm,rr,zz,hr,hz,W=c.geo(i,j); E,C=c.ops(i,j); f=c.halves(i,j,E,C); W=W.ravel()
                d=[4*sum(abs(f[s][q])**2 for q in range(6)) for s in (0,1)]     # maximum over phi of |field|^2 is at most this
                en+=np.pi*sum(np.sum(W*x) for x in d); vol+=2*2*np.pi*W.sum(); mx=max(mx,d[0].max(),d[1].max())
    print(json.dumps(dict(region=n,mean=en/vol if vol else None,max=mx,energy=en,volume=vol)),flush=True)
