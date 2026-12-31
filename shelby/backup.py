"""Worst k failures when every pump has its own standby generator, compared with the network as it is."""
import sys,json,numpy as np
import model as m
k=int(sys.argv[1]);print('ratings',{c:N for c,(n,N) in m.N['src'].items()})
if k==1:
    import json as J
    o=J.load(open('data/power/power.json'))['_object'];q=J.loads(o['trafo']['_object']);r=[dict(zip(q['columns'],x)) for x in q['data']];print('TRAFO',[(x['name'],x['sn_mva']) for x in r])
    L={};[L.setdefault(n,0) for n,p in m.N['load'].values()]
    for n,p in m.N['load'].values(): L[n]+=p
    print('LOADS',sorted(((round(v,2),n) for n,v in L.items()),reverse=True)[:8]);print('PLINK TF',[l for l in m.N['plink'] if 'TF' in l[0]][:40])
r=m.worst(k,a=float(sys.argv[2]) if len(sys.argv)>2 else .5,tl=500);print('AS IS k',k,'loss %.4f bound %.4f'%(1-r[0],1-r[1]),[m.COMP[i] for i in r[2]],flush=True)
# standby power: the pump column no longer draws from the grid
A=m.A.tolil()
for j,c in enumerate(m.C):
    if c[5] is not None and m.COMP[c[5]] in m.pm: A[m.node[m.pm[m.COMP[c[5]]][0]],j]=0
m.A=A.tocsr();r=m.worst(k,a=float(sys.argv[2]) if len(sys.argv)>2 else .5,tl=500);print('STANDBY k',k,'loss %.4f bound %.4f'%(1-r[0],1-r[1]),[m.COMP[i] for i in r[2]],'check',1-m.value(r[2],float(sys.argv[2]) if len(sys.argv)>2 else .5),flush=True)
P={c for c in m.COMP if c.startswith('P_')};al=[i for i,c in enumerate(m.COMP) if c in P];print('all power failed: water share served with standby',m.value(al,0.),flush=True)
