"""056 round-2 GHA: stronger R7 relaxation by more traversal bins, continuing from the replayed Group-I leaf set.
Start: the 331 leaves after the 49 Group-I splits (data/i_refine.json, verified separately by
`NBINS=4 python3 i_refine.py --replay`).  Each step takes the current worst leaf and either
  (a) 'reweight': re-solves the R7 weighted-traversal certificate on that leaf with NBINS bins (once per leaf), or
  (b) 'split'   : splits it at the (Vs,Gr) midpoint into 4 children (R6 crossing + NBINS-bin R7 for each child).
Acceptance is only by the exact Bernstein verifiers (c6.verify / c7.verify); LP only proposes.
Run:    NBINS=8 python3 i_bins.py run <deadline_seconds>      (writes data/i_bins<NBINS>.json after every step)
Replay: NBINS=8 python3 i_bins.py --replay                    (no LP; re-verifies every new certificate)"""
import sys, json, time, os
import r6_crossing as c6, r7_cross as c7
import i_refine as ir
from r5_global import Q
NB = c7.nb
OUT = ir.D/('i_bins%d.json' % NB)
def start_leaves():
    X = json.load(open(ir.OUT)); L = ir.initial_leaves()
    for st in X['steps']:
        j = next(i for i, l in enumerate(L) if l['Vs'] == st['Vs'] and l['Gr_mS'] == st['Gr_mS']); L.pop(j)
        L.extend(ir.leaf_of(r) for r in st['children'])
    return L
def find(L, Vs, Gr): return next(i for i, l in enumerate(L) if l['Vs'] == Vs and l['Gr_mS'] == Gr)
def apply_reweight(leaf, w):
    cb = dict(leaf['cb']); cb['cross'] = str(min(Q(cb['cross']), Q(w['cross_exact'])))
    return dict(Vs=leaf['Vs'], Gr_mS=leaf['Gr_mS'], cb=cb, up=w['upper_exact'], src='bins%d' % NB)
def verify_weighted(v0, v1, g0, g1, w):
    H = [list(map(Q, h)) for h in w['profiles']]; ws = list(map(Q, w['weights_exact']))
    assert all(min(h) >= 0 and len(h) == NB for h in H)
    assert ws[0] == Q(w['cross_exact']) and len(ws) == 5+len(H) and min(ws[:-1]) >= 0
    m = c7.verify(ws, list(c7.tensors(v0, v1, g0, g1, H))); assert m >= 0
def replay():
    X = json.load(open(OUT)); assert X['nbins'] == NB
    L = start_leaves(); cnt = 0
    for st in X['steps']:
        j = find(L, st['Vs'], st['Gr_mS']); par = L.pop(j); pa = {s: Q(v) for s, v in par['cb'].items()}
        v0, v1 = map(Q, par['Vs']); g0, g1 = map(Q, par['Gr_mS'])
        if st['type'] == 'reweight':
            w = st['weighted']; assert w['method'] == 'R7 weighted'
            verify_weighted(v0, v1, g0, g1, w); cnt += 1
            top = max(Q(w['cross_exact']), pa['min_ge_a'], pa['max_le_b'])
            assert top == Q(w['upper_exact']) and top < Q(par['up'])
            L.append(apply_reweight(par, w)); continue
        assert st['type'] == 'split' and len(st['children']) == 4
        for row, (a, b, c, d) in zip(st['children'], ir.kids(par['Vs'], par['Gr_mS'])):
            assert row['Vs'] == list(map(str, [a, b])) and row['Gr_mS'] == list(map(str, [c, d])); cs = {}
            for r in row['cases']:
                s = r['case']; eta = Q(r['eta_exact']); assert eta <= pa[s]
                if r['method'] == 'inherited': assert eta == pa[s]
                else:
                    w = list(map(Q, r['weights_exact'])); assert w[0] == eta and min(w[:-1]) >= 0
                    assert c6.verify(w, list(c6.tensors(a, b, c, d, s == 'cross')), c6.mask(s)) >= 0; cnt += 1
                cs[s] = eta
            assert set(cs) == {'min_ge_a', 'max_le_b', 'cross'}
            top = max(cs.values()); w = row['weighted']
            if w['method'] == 'R7 weighted':
                verify_weighted(a, b, c, d, w); cnt += 1; top = max(Q(w['cross_exact']), cs['min_ge_a'], cs['max_le_b'])
            assert Q(row['upper_exact']) == top; L.append(ir.leaf_of(row))
    U = max(Q(l['up']) for l in L)
    return dict(nbins=NB, certificates=cnt, steps=len(X['steps']), leaves=len(L), upper_exact=str(U), upper_percent=float(100*U))
if __name__ == '__main__':
    if '--replay' in sys.argv:
        r = replay(); print(r); json.dump(r, open(ir.D/('i_bins%d_replay.json' % NB), 'w'), indent=2); sys.exit()
    deadline = float(sys.argv[2]); t0 = time.time()
    X = json.load(open(OUT)) if OUT.exists() else dict(nbins=NB, steps=[])
    L = start_leaves(); tried = set()
    for st in X['steps']:
        j = find(L, st['Vs'], st['Gr_mS']); par = L.pop(j)
        if st['type'] == 'reweight': L.append(apply_reweight(par, st['weighted'])); tried.add((tuple(par['Vs']), tuple(par['Gr_mS'])))
        else: L.extend(ir.leaf_of(r) for r in st['children']); tried.update((tuple(r['Vs']), tuple(r['Gr_mS'])) for r in st['children'])
    print('NBINS', NB, 'start upper', float(max(Q(l['up']) for l in L)), 'leaves', len(L), flush=True)
    it = 0
    while time.time()-t0 < deadline:
        t = time.time(); j = max(range(len(L)), key=lambda i: Q(L[i]['up'])); par = L[j]; key = (tuple(par['Vs']), tuple(par['Gr_mS']))
        if key not in tried:
            tried.add(key)
            r = dict(Vs=par['Vs'], Gr_mS=par['Gr_mS'], upper_exact=par['up'], cases=[dict(case=s, eta_exact=par['cb'][s]) for s in ('min_ge_a', 'max_le_b', 'cross')])
            w = c7.solve(r)
            if w['method'] == 'R7 weighted' and Q(w['upper_exact']) < Q(par['up']):
                L.pop(j); L.append(apply_reweight(par, w)); X['steps'].append(dict(type='reweight', Vs=par['Vs'], Gr_mS=par['Gr_mS'], parent_up=par['up'], weighted=w))
                OUT.write_text(json.dumps(X, indent=1))
                print(it, 'reweight', par['Vs'], par['Gr_mS'], float(Q(par['up'])), '->', float(Q(w['upper_exact'])), 'global', float(max(Q(l['up']) for l in L)), '%.0fs' % (time.time()-t), flush=True)
            else:
                print(it, 'reweight no gain', par['Vs'], par['Gr_mS'], float(Q(par['up'])), '%.0fs' % (time.time()-t), flush=True)
        else:
            L.pop(j); ch = ir.split(par)
            X['steps'].append(dict(type='split', Vs=par['Vs'], Gr_mS=par['Gr_mS'], parent_up=par['up'], children=ch))
            L.extend(ir.leaf_of(r) for r in ch); tried.update((tuple(r['Vs']), tuple(r['Gr_mS'])) for r in ch)
            OUT.write_text(json.dumps(X, indent=1))
            print(it, 'split', par['Vs'], par['Gr_mS'], float(Q(par['up'])), '->', [round(float(Q(r['upper_exact'])), 8) for r in ch], 'global', float(max(Q(l['up']) for l in L)), '%.0fs' % (time.time()-t), flush=True)
        it += 1
    print('final upper', float(max(Q(l['up']) for l in L)), 'steps', len(X['steps']))
