"""032: per-copy type table WITH the operation structure, from the author's scheduler.build (copy of HETCOMP_R10).
For each mode choice cs of the 6 tasks (memory and error budgets relaxed, per-device dynamic caps kept, exactly as
types032.py), record: D = sum p*w, C = sum p*c, err, per-device memory, and the operation DAG of one copy
(op = (machine, duration); machines CPU, GPU, NPU, BUS; edges = precedences, with bus transfers inserted by build).
Usage: python3 -I types032x.py <HETCOMP_R10 root> <out.json>"""
import sys, json, itertools, copy
from pathlib import Path
root = sys.argv[1]; sys.path.insert(0, root + '/code')
from scheduler import build, load, validate
b = load(Path(root) / 'data/instance.json')
x = copy.deepcopy(b); x['error_budget'] = 10**9; x['device_mem_mib'] = {r: 10**9 for r in x['device_mem_mib']}
M = {'CPU': 0, 'GPU': 1, 'NPU': 2, 'BUS': 3}
rows = []
for cs in itertools.product(*[range(len(t['modes'])) for t in b['tasks']]):
    r = build(x, list(cs))
    if r is None: continue
    ops, edges, mem, err = r
    names = list(ops)
    ix = {v: i for i, v in enumerate(names)}
    D = sum(p * w for _, p, w, c in ops.values()); C = sum(p * c for _, p, w, c in ops.values())
    rows.append(dict(cs=list(cs), D=D, C=C, err=err, mem=[mem['CPU'], mem['GPU'], mem['NPU']],
                     names=names, ops=[[M[ops[v][0]], ops[v][1]] for v in names],
                     edges=[[ix[a], ix[c]] for a, c in edges]))
caps = {k: 10 * v for k, v in b['device_mem_mib'].items()}
inst = dict(copies=10, error_budget=10 * b['error_budget'], mem_caps=[caps['CPU'], caps['GPU'], caps['NPU']],
            idle_w=b['idle_w'], idle_cost=b['idle_cost_per_ms'], deadline=10 * b['deadline_ms'],
            power_envelope_trivial=b['idle_w'] + sum(b['device_dyn_cap_w'].values()) <= b['facility_power_envelope_w'])
assert inst['power_envelope_trivial'] and b['idle_w'] == 12 and b['idle_cost_per_ms'] == 1
json.dump(dict(instance=inst, types=rows), open(sys.argv[2], 'w'))
print('types', len(rows), 'max ops/copy', max(len(r['ops']) for r in rows), 'inst', inst)
