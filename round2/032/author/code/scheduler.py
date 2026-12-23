#!/usr/bin/env python3
"""Exact resource-order enumeration and a feasible scalable list heuristic.
Integer ms/mJ; one exclusive engine per device and one shared DMA bus.
All input/output buffers and workspaces are statically reserved. No runtime power gating.
"""
from itertools import product, permutations
from collections import defaultdict
from pathlib import Path
import argparse, csv, json, time

ROOT = Path(__file__).resolve().parents[1]

def load(path):
    d=json.loads(Path(path).read_text()); validate(d); return d

def validate(d):
    ids=[t['id'] for t in d['tasks']]; assert len(ids)==len(set(ids)) and ids
    pos={v:i for i,v in enumerate(ids)}
    assert all(a in pos and b in pos and pos[a]<pos[b] and isinstance(q,int) and q>0 for a,b,q in d['edges'])
    assert len({(a,b) for a,b,q in d['edges']})==len(d['edges'])
    assert d['bus_mib_per_ms']>0 and d['bus_setup_ms']>=0 and d['bus_dyn_w']>=0 and d['bus_cost_per_ms']>=0
    assert d['idle_w']>=0 and d['idle_cost_per_ms']>=0 and d['deadline_ms']>0 and d['error_budget']>=0
    assert d['idle_w']+sum(d['device_dyn_cap_w'].values()) <= d['facility_power_envelope_w']
    assert 0<=d['bus_dyn_w']<=d['device_dyn_cap_w']['BUS']
    for t in d['tasks']:
        assert t['modes']
        for m in t['modes']:
            r,name,p,w,mem,err,c=m
            assert r in d['device_mem_mib'] and r in d['device_dyn_cap_w'] and r!='BUS'
            assert all(isinstance(x,int) for x in [p,w,mem,err,c]) and p>0 and min(w,mem,err,c)>=0
    for r,v in d['device_mem_mib'].items(): assert v>=0

def build(d, choices):
    """Return (ops, precedences, memory, error) or None. op=(resource,duration,power,cost-rate)."""
    m={t['id']:t['modes'][k] for t,k in zip(d['tasks'],choices)}
    err=sum(x[5] for x in m.values())
    if err>d['error_budget']: return None
    mem={r:0 for r in d['device_mem_mib']}
    ops={}; edges=[]
    for v,(r,name,p,w,space,e,c) in m.items():
        if w>d['device_dyn_cap_w'][r]: return None
        mem[r]+=space; ops[v]=(r,p,w,c)
    for a,b,q in d['edges']:
        ra,rb=m[a][0],m[b][0]; mem[ra]+=q
        if ra!=rb:
            mem[rb]+=q
            x=f'{a}->{b}'; p=d['bus_setup_ms']+(q+d['bus_mib_per_ms']-1)//d['bus_mib_per_ms']
            ops[x]=('BUS',p,d['bus_dyn_w'],d['bus_cost_per_ms']); edges.extend([(a,x),(x,b)])
        else: edges.append((a,b))
    if any(mem[r]>d['device_mem_mib'][r] for r in mem): return None
    return ops,edges,mem,err

def earliest(ops, edges):
    nxt={v:[] for v in ops}; deg={v:0 for v in ops}; s={v:0 for v in ops}
    for a,b in edges: nxt[a].append(b); deg[b]+=1
    ready=[v for v in ops if deg[v]==0]; n=0
    while ready:
        v=ready.pop(); n+=1; f=s[v]+ops[v][1]
        for b in nxt[v]:
            s[b]=max(s[b],f); deg[b]-=1
            if deg[b]==0: ready.append(b)
    return s if n==len(ops) else None

def exact_order(ops,edges):
    """Enumerate all per-resource permutations, discarding cycles. Exact integer longest paths."""
    groups=defaultdict(list)
    for v,(r,*_) in ops.items(): groups[r].append(v)
    # Safe pruning: any direct precedence within a resource must be respected.
    orders=[]
    for group in groups.values():
        direct=[(a,b) for a,b in edges if a in group and b in group]
        valid=[]
        for seq in permutations(group):
            ix={v:i for i,v in enumerate(seq)}
            if all(ix[a]<ix[b] for a,b in direct): valid.append(seq)
        orders.append(valid)
    best=None; visited=0; acyclic=0
    for seqs in product(*orders):
        visited+=1
        added=[(a,b) for seq in seqs for a,b in zip(seq,seq[1:])]
        s=earliest(ops,edges+added)
        if s is None: continue
        acyclic+=1; t=max(s[v]+ops[v][1] for v in ops)
        if best is None or t<best[0]: best=(t,s)
    assert best is not None
    return best,visited,acyclic

def list_order(ops,edges):
    """Precedence-ready list scheduler prioritized by longest remaining path."""
    nxt={v:[] for v in ops}; pred={v:[] for v in ops}
    for a,b in edges: nxt[a].append(b); pred[b].append(a)
    rank={}; deg={v:len(nxt[v]) for v in ops}; leaves=[v for v in ops if not deg[v]]
    while leaves:
        v=leaves.pop(); rank[v]=ops[v][1]+max((rank[w] for w in nxt[v]),default=0)
        for w in pred[v]:
            deg[w]-=1
            if not deg[w]: leaves.append(w)
    assert len(rank)==len(ops)
    free=defaultdict(int); s={}; finish={}; ready=[v for v in ops if not pred[v]]
    indeg={v:len(pred[v]) for v in ops}
    while ready:
        v=min(ready,key=lambda v:(-rank[v],v)); ready.remove(v)
        r,p,w,c=ops[v]; s[v]=max(free[r],max((finish[a] for a in pred[v]),default=0)); finish[v]=s[v]+p; free[r]=finish[v]
        for u in nxt[v]:
            indeg[u]-=1
            if not indeg[u]: ready.append(u)
    return max(finish.values()),s

def result(d,choices,built,ts):
    ops,edges,mem,err=built; t,s=ts
    en=d['idle_w']*t+sum(p*w for r,p,w,c in ops.values())
    cost=d['idle_cost_per_ms']*t+sum(p*c for r,p,w,c in ops.values())
    return {'T_ms':t,'E_mJ':en,'cost':cost,'error':err,'choices':list(choices),'memory_mib':mem,'starts_ms':s,
            'ops':{v:list(op) for v,op in ops.items()},'transfer_mib':sum(q for a,b,q in d['edges'] if ops[a][0]!=ops[b][0])}

def verify(d,row):
    b=build(d,row['choices']); assert b is not None
    ops,edges,mem,err=b; s=row['starts_ms']; assert set(s)==set(ops)
    assert all(isinstance(t,int) and t>=0 for t in s.values())
    assert all(s[a]+ops[a][1]<=s[b] for a,b in edges)
    for a in ops:
        for b in ops:
            if a!=b and ops[a][0]==ops[b][0]: assert s[a]+ops[a][1]<=s[b] or s[b]+ops[b][1]<=s[a]
    t=max(s[v]+ops[v][1] for v in ops)
    assert row==result(d,row['choices'],(ops,edges,mem,err),(t,s))
    # Exact discrete power and energy cross-check independent of event-sum calculation.
    profile=[d['idle_w']+sum(w for v,(r,p,w,c) in ops.items() if s[v]<=k<s[v]+p) for k in range(t)]
    assert max(profile)<=d['facility_power_envelope_w'] and sum(profile)==row['E_mJ']
    return t<=d['deadline_ms']

KEYS=('T_ms','E_mJ','cost','error')
def key(row): return tuple(row[k] for k in KEYS)
def dominates(a,b): return all(x<=y for x,y in zip(a,b)) and a!=b

def frontier(rows):
    uniq={}
    for r in rows: uniq.setdefault(key(r),r)
    return [r for k,r in sorted(uniq.items()) if not any(dominates(q,k) for q in uniq)]

def exact(d):
    rows=[]; attempts=eligible=visited=acyclic=0; tic=time.perf_counter()
    for cs in product(*(range(len(t['modes'])) for t in d['tasks'])):
        attempts+=1; b=build(d,cs)
        if b is None: continue
        eligible+=1; ts,v,a=exact_order(b[0],b[1]); visited+=v; acyclic+=a
        r=result(d,cs,b,ts); ok=verify(d,r)
        if ok: rows.append(r)
    return rows,frontier(rows),{'assignments':attempts,'eligible':eligible,'orders_tested':visited,'acyclic_orders':acyclic,'deadline_feasible_assignments':len(rows),'wall_s':time.perf_counter()-tic}

def score(r,d):
    # exact integer weights, penalty only for search, never for certification
    return (max(0,r['T_ms']-d['deadline_ms']),r['E_mJ'],r['T_ms'],r['cost'],r['error'])

def heuristic(d,passes=5):
    """Bounded-width beam initialization, then multi-seed coordinate search.
    O(passes*n*m) list evaluations per seed, excluding beam construction.
    Can fail to find a feasible schedule even if one exists; never asserts infeasibility.
    """
    # Bounded beam on partial assignments; monotone reservations/error permit safe rejection.
    # Beam truncation is heuristic and is not an infeasibility proof.
    seeds=[]
    width=12
    for target in ('energy','time','error'):
        beam=[((),0,0,0,{r:0 for r in d['device_mem_mib']})]
        for i,t in enumerate(d['tasks']):
            nxt=[]; prev={u['id']:j for j,u in enumerate(d['tasks'][:i])}
            for cs,en,tm,er,mem in beam:
                for k,m in enumerate(t['modes']):
                    r,name,p,w,space,e,c=m
                    if w>d['device_dyn_cap_w'][r] or er+e>d['error_budget']: continue
                    mm=mem.copy(); mm[r]+=space; ee=en+p*w; tt=tm+p
                    for a,b,q in d['edges']:
                        if b==t['id']:
                            ra=d['tasks'][prev[a]]['modes'][cs[prev[a]]][0]; mm[ra]+=q
                            if ra!=r:
                                mm[r]+=q; dt=d['bus_setup_ms']+(q+d['bus_mib_per_ms']-1)//d['bus_mib_per_ms']
                                ee+=dt*d['bus_dyn_w']; tt+=dt
                    if any(mm[r]>d['device_mem_mib'][r] for r in mm): continue
                    nxt.append((cs+(k,),ee,tt,er+e,mm))
            def priority(x):
                cs,en,tm,er,mem=x
                return {'energy':(en,tm,er,cs),'time':(tm,en,er,cs),'error':(er,en,tm,cs)}[target]
            beam=sorted(nxt,key=priority)[:width]
        seeds.extend(x[0] for x in beam[:3])
    seeds=list(dict.fromkeys(seeds+[tuple(0 for t in d['tasks'])]))
    best=None; evaluations=0
    def evalc(cs):
        nonlocal evaluations
        evaluations+=1; b=build(d,cs)
        if b is None: return None
        return result(d,cs,b,list_order(b[0],b[1]))
    for seed in seeds:
        curr=evalc(seed)
        if curr is None: continue
        for _ in range(passes):
            improved=False
            for i,t in enumerate(d['tasks']):
                candidates=[curr]
                for k in range(len(t['modes'])):
                    cs=curr['choices'].copy(); cs[i]=k; r=evalc(cs)
                    if r is not None: candidates.append(r)
                nxt=min(candidates,key=lambda r:score(r,d))
                if score(nxt,d)<score(curr,d): curr=nxt; improved=True
            if not improved: break
        if best is None or score(curr,d)<score(best,d): best=curr
    if best is None or not verify(d,best): return None,evaluations
    return best,evaluations

def main():
    p=argparse.ArgumentParser(); p.add_argument('--instance',default=ROOT/'data/instance.json',type=Path); p.add_argument('--output',default=ROOT/'verification',type=Path); p.add_argument('--heuristic-only',action='store_true'); a=p.parse_args()
    d=load(a.instance); a.output.mkdir(parents=True,exist_ok=True)
    h,ev=heuristic(d); out={'heuristic':h,'heuristic_evaluations':ev}
    if not a.heuristic_only:
        rows,front,stats=exact(d); out.update(stats=stats,pareto=front,minimum_energy=min(rows,key=lambda r:(r['E_mJ'],r['T_ms'],r['cost'],r['error'])) if rows else None)
        with (a.output/'pareto.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=KEYS+('transfer_mib',)); w.writeheader(); w.writerows({k:r[k] for k in w.fieldnames} for r in front)
        if h and rows: out['heuristic_energy_gap_mJ']=h['E_mJ']-out['minimum_energy']['E_mJ']
    (a.output/'scheduler_results.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in ('pareto','minimum_energy','heuristic')},indent=2)); print('minimum energy:',key(out['minimum_energy']) if out.get('minimum_energy') else None,'heuristic:',key(h) if h else None)
if __name__=='__main__': main()
