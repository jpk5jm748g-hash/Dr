#!/usr/bin/env python3
"""R02 exact bound and witness validation; standard library, no solver tolerance."""
from scheduler import *
from fractions import Fraction as Q
from itertools import combinations_with_replacement
import copy, math

def scaled(base,k=10):
    d=copy.deepcopy(base)
    d['tasks']=[{'id':f'{i:02d}_{t["id"]}','modes':t['modes']} for i in range(k) for t in base['tasks']]
    d['edges']=[[f'{i:02d}_{a}',f'{i:02d}_{b}',q] for i in range(k) for a,b,q in base['edges']]
    d['device_mem_mib']={r:k*v for r,v in base['device_mem_mib'].items()}
    d['deadline_ms']=k*base['deadline_ms']; d['error_budget']=k*base['error_budget'];validate(d);return d

def certify():
    base=load(ROOT/'data/instance.json'); k=10; d=scaled(base,k)
    x=copy.deepcopy(base);x['error_budget']=10**9;x['device_mem_mib']={r:10**9 for r in x['device_mem_mib']}
    rs=list(d['device_mem_mib'])+['BUS']; assert rs==['CPU','GPU','NPU','BUS']
    lam=[Q(57,7),Q(0),Q(0),Q(27,7)];mu=Q(842,35);assert sum(lam)==d['idle_w'] and min(lam)>=0 and mu>=0
    # Every bus operation has a preceding and succeeding compute operation,
    # each of duration >=2. If no transfer occurs, a job's A->B path is >=4.
    assert min(m[2] for t in base['tasks'] for m in t['modes'])>=2
    assert base['edges'] and base['bus_setup_ms']>=0
    rows=[]
    for cs in product(*(range(len(t['modes'])) for t in x['tasks'])):
        b=build(x,cs)
        if b is None: continue
        ops,edges,mem,err=b;loads=[sum(p for r,p,w,c in ops.values() if r==rr) for rr in rs]
        en=sum(p*w for r,p,w,c in ops.values());score=Q(en)+sum(l*v for l,v in zip(lam,loads))+mu*err
        rows.append(dict(choices=cs,energy=en,loads=loads,error=err,memory=list(mem.values()),score=score))
    z=min(r['score'] for r in rows); L=k*z-mu*d['error_budget']+4*lam[-1];threshold=4415
    eligible=[r for r in rows if r['score']-z<=threshold-L]
    counts={'multisets':0,'price_eligible':0,'memory_error_eligible':0};relaxed_min=None
    for ix in combinations_with_replacement(range(len(eligible)),k):
        counts['multisets']+=1; rr=[eligible[i] for i in ix]
        if sum(r['score']-z for r in rr)>threshold-L:continue
        counts['price_eligible']+=1
        if sum(r['error'] for r in rr)>d['error_budget']:continue
        if any(sum(r['memory'][j] for r in rr)>cap for j,cap in enumerate(d['device_mem_mib'].values())):continue
        counts['memory_error_eligible']+=1
        l=[sum(r['loads'][j] for r in rr) for j in range(4)];t=max(l[0],l[1],l[2],l[3]+4)
        en=sum(r['energy'] for r in rr)+d['idle_w']*t
        relaxed_min=en if relaxed_min is None else min(relaxed_min,en)
        assert en>threshold
    witness=json.loads((ROOT/'verification/r02_witness.json').read_text());assert verify(d,witness)
    ub=witness['E_mJ'];lb=threshold+1; assert ub>=lb
    out=dict(candidate_count=len(rows),price_min=str(z),rational_lower_bound=str(L),threshold_excluded=threshold,retained_types=len(eligible),**counts,minimum_load_relaxation_for_retained_multisets=relaxed_min,lower_mJ=lb,upper_mJ=ub,witness_time_ms=witness['T_ms'],regret_bound=str(Q(ub-lb,lb)),efficiency_fraction=str(Q(lb,ub)),peak_W=max(d['idle_w']+sum(w for v,(r,p,w,c) in witness['ops'].items() if witness['starts_ms'][v]<=t<witness['starts_ms'][v]+p) for t in range(witness['T_ms'])))
    (ROOT/'verification/r02_integer_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2));return out
if __name__=='__main__':certify()
