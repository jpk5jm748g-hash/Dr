"""Interaction model (energy.py) against the full boundary element solution (layout.py) at random layouts of three devices in a circular site.
usage: cross.py <site radius> <seed> <minutes>"""
import sys,time,numpy as np,layout as L,energy as EN
Rs,sd,TM=float(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3])*60;rg=np.random.default_rng(1000+sd);t0=time.time();iso=L.solve([(0.,0.)],12,[0.]);t1=0
while time.time()-t0+t1*1.15<TM:
    t=time.time()
    while 1:
        r=Rs*np.sqrt(rg.uniform(0,1,3));a=rg.uniform(0,2*np.pi,3);P=np.stack([r*np.cos(a),r*np.sin(a)],1)
        if min(np.hypot(*(P[i]-P[j])) for i,j in((0,1),(0,2),(1,2)))>=26: break
    m=L.model([tuple(q) for q in P],12,iso);e,x=L.optimum(m,3)
    D=rg.uniform(5e4,1e6,2000);I=rg.uniform(0,2e6,2000);D[:1200]=rg.uniform(2e5,3.6e5,1200);I[:1200]=rg.uniform(1e5,4e5,1200);D[0],I[0]=x;q=EN.energy(P,D,I);j=q.argmax();b=(q[j],D[j],I[j])
    for s in range(8): D=np.clip(b[1]+rg.normal(size=600)*2e4*.5**s,5e4,1e6);I=np.clip(b[2]+rg.normal(size=600)*3e4*.5**s,0,2e6);D[0],I[0]=b[1:];q=EN.energy(P,D,I);j=q.argmax();b=(q[j],D[j],I[j])
    t1=max(t1,time.time()-t);print('CROSS site %.4f full %.4f model %.4f rel %.5f'%(Rs,e,b[0],b[0]/e-1),'P',np.round(P,3).tolist(),'t %.0f'%(time.time()-t),flush=True)
