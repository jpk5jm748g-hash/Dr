#!/usr/bin/env python3
"""Section 14.7, Theorem 27 (p. 14275): the recovery certificate of QUENCH_R13/code/r06_mqe.py, unchanged
except for the slab length dt and the number of slabs.  Tests the energies Q = QLO, QLO+0.1, ... for the shard.
usage: mqe_lower_fine.py DT_DEN NSLABS QLO_TENTHS QHI_TENTHS SHARD NSHARD"""
import sys,json,time
src=open(sys.argv[7]).read().split('def verify_lower')[0]; exec(src)
dden,ns,qlo,qhi,k,nsh=map(int,sys.argv[1:7])
def verify(QJ,dt,nsl):
    m=QJ/C; amp=Q(1)
    for j in range(1,nsl+1):
        t0=(j-1)*dt;t1=j*dt;g=GLOB
        if t0>0:
            cap=m*amp*max(heat(t0),expup(GLOB*dt/C)*heat(t1)); z=ceil_grid(b+cap,10000); g=gamma(z)
        amp=ceil_grid(amp*expup(g*dt/C),10**10); cap=m*amp*heat(t1)
        if b+cap<Q('84.37'):return True,float(t1),float(cap)
    return False,None,None
T0=time.time()
for q10 in range(qlo+k,qhi+1,nsh):
    ok,t,cap=verify(Q(q10,10),Q(1,dden),ns)
    print('MQE',json.dumps(dict(dt=f'1/{dden}',Q=q10/10,passed=ok,t=t,excess=cap,s=round(time.time()-T0))),flush=True)
