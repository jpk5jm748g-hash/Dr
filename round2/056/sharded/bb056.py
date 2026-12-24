#!/usr/bin/env python3
"""056 sharded branch-and-bound over the R8/Group-I leaves (exact acceptance only).

State file = i_bins format {nbins, steps:[...]}: the list of accepted 'reweight' / 'split' steps applied, in order,
on top of the replayed Group-I leaf set (331 leaves, 540 certificates).  LP (HiGHS) only proposes multipliers;
every step is accepted by the author's exact tensor-Bernstein verifiers (c6.verify / c7.verify, integer
floor/ceil at scale 1e15 and exact Fraction dot products).  The final check is an independent replay with no LP.

  bb056.py plan   <state.json> <nshards> <plan.json>            pick the worst leaves, deal them out round-robin
  bb056.py shard  <state.json> <plan.json> <idx> <deadline_s> <out.json>
  bb056.py merge  <state.json> <shard_dir> <out_state.json>      concatenate shard steps (disjoint subtrees)
  bb056.py verify <state.json> <report.json>                     exact replay of Group I + all steps; exit 0 iff OK
  bb056.py verifyshards <state.json> <shard_dir> <group> <ngroups> <out_dir>
                                    exact replay (no LP) of the steps of every shard file with index % ngroups == group,
                                    each on top of the (already verified) leaves of state.json; one report per shard
  bb056.py checkreports <state.json> <out_state.json> <report_dir>
                                    every shard merged into out_state.json must have an OK report with the same
                                    SHA-256; prints the global exact upper bound of the merged leaf set; exit 0 iff OK
Environment: NBINS (default 4), R7STEPS (default 40), TARGET (default 0.20 = the R7 solver's own floor),
             PER_SHARD (leaves per shard in the plan, default 2)."""
import sys, os, json, time
from pathlib import Path
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / 'rtd'))
os.environ.setdefault('R7STEPS', '40')
import r6_crossing as c6, r7_cross as c7
import i_refine as ir
import i_bins as ib
from r5_global import Q
NB = c7.nb
TARGET = Q(os.environ.get('TARGET', '0.20'))
key = lambda l: (tuple(l['Vs']), tuple(l['Gr_mS']))


def load_state(p):
    if p == '-' or not os.path.exists(p): return dict(nbins=NB, steps=[])
    X = json.load(open(p)); assert X['nbins'] == NB, (X['nbins'], NB); return X


def leaves_of(X):
    """Apply the steps without verification (as i_bins.run does) -> current leaves and the 'tried' set."""
    D = {}; tried = set()                 # insertion-ordered dict = same order as list pop/append, O(1) lookup
    for l in ib.start_leaves(): D[key(l)] = l
    for st in X['steps']:
        par = D.pop((tuple(st['Vs']), tuple(st['Gr_mS'])))     # KeyError if the leaf is absent (overlapping shards)
        if st['type'] == 'reweight':
            n = ib.apply_reweight(par, st['weighted']); D[key(n)] = n; tried.add(key(par))
        else:
            for r in st['children']:
                n = ir.leaf_of(r); D[key(n)] = n
            tried.update(key(r) for r in st['children'])
    return list(D.values()), tried


def plan(state, nsh, out):
    X = load_state(state); L, tried = leaves_of(X)
    L.sort(key=lambda l: Q(l['up']), reverse=True)
    U = Q(L[0]['up']); per = int(os.environ.get('PER_SHARD', '2'))
    k = 0
    while k < len(L) and k < nsh * per and Q(L[k]['up']) > TARGET: k += 1
    sel = L[:k]; floor = Q(L[k]['up']) if k < len(L) else Q(0)
    sh = [[] for _ in range(nsh)]
    for i, l in enumerate(sel): sh[i % nsh].append([l['Vs'], l['Gr_mS']])
    sh = [s for s in sh if s]
    json.dump(dict(nbins=NB, upper_exact=str(U), floor_exact=str(floor), target=str(TARGET), shards=sh), open(out, 'w'), indent=1)
    print('plan: global upper %.9f %%, %d leaves on %d shards, floor (next leaf) %.9f %%' % (100 * float(U), k, len(sh), 100 * float(floor)))
    print('MATRIX=' + json.dumps(list(range(len(sh)))))


def shard(state, planf, idx, deadline, out):
    t0 = time.time(); X = load_state(state); P = json.load(open(planf)); L, tried = leaves_of(X)
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    mine = {(tuple(v), tuple(g)) for v, g in P['shards'][idx]}
    M = [l for l in L if key(l) in mine]; assert len(M) == len(mine), 'plan does not match state'
    stop = max(Q(P['floor_exact']), TARGET); steps = []; est = 60.0
    print('shard', idx, 'leaves', len(M), 'local max %.9f' % float(max(Q(l['up']) for l in M)), 'stop at %.9f' % float(stop), flush=True)
    def save(reason):
        json.dump(dict(nbins=NB, shard=idx, steps=steps, stop=reason,
                       local_max=str(max(Q(l['up']) for l in M)), seconds=time.time() - t0), open(out, 'w'), indent=1)
    save('started')
    while True:
        j = max(range(len(M)), key=lambda i: Q(M[i]['up'])); par = M[j]
        if Q(par['up']) <= stop: save('local max <= floor/target'); break
        if time.time() - t0 + est > deadline: save('deadline'); break
        t = time.time()
        if key(par) not in tried:
            tried.add(key(par))
            r = dict(Vs=par['Vs'], Gr_mS=par['Gr_mS'], upper_exact=par['up'],
                     cases=[dict(case=s, eta_exact=par['cb'][s]) for s in ('min_ge_a', 'max_le_b', 'cross')])
            w = c7.solve(r)
            if w['method'] == 'R7 weighted' and Q(w['upper_exact']) < Q(par['up']):
                M.pop(j); M.append(ib.apply_reweight(par, w))
                steps.append(dict(type='reweight', Vs=par['Vs'], Gr_mS=par['Gr_mS'], parent_up=par['up'], weighted=w))
                print('reweight', float(Q(par['up'])), '->', float(Q(w['upper_exact'])), '%.0fs' % (time.time() - t), flush=True)
            else:
                print('reweight no gain', float(Q(par['up'])), '%.0fs' % (time.time() - t), flush=True)
        else:
            M.pop(j); ch = ir.split(par)
            steps.append(dict(type='split', Vs=par['Vs'], Gr_mS=par['Gr_mS'], parent_up=par['up'], children=ch))
            M.extend(ir.leaf_of(r) for r in ch); tried.update(key(r) for r in ch)
            print('split', float(Q(par['up'])), '->', [round(float(Q(r['upper_exact'])), 8) for r in ch], '%.0fs' % (time.time() - t), flush=True)
            est = max(est, 1.3 * (time.time() - t))
        save('running')
    print('shard', idx, 'steps', len(steps), 'local max %.9f' % float(max(Q(l['up']) for l in M)), flush=True)


def merge(state, d, out):
    X = load_state(state); L, _ = leaves_of(X); keys = {key(l) for l in L}
    fs = sorted(Path(d).rglob('bb056_shard_*.json')); n = 0; seen = set(); H = {}
    for f in fs:
        S = json.load(open(f)); assert S['nbins'] == NB
        if S['shard'] in seen: continue
        seen.add(S['shard']); H[str(S['shard'])] = _sha(f)
        for st in S['steps']: X['steps'].append(st); n += 1
    leaves_of(X)          # raises if two shards touched the same leaf (cannot happen with disjoint plans)
    json.dump(X, open(out, 'w'), indent=1)
    L2, _ = leaves_of(X)
    U0 = max(Q(l['up']) for l in L); U1 = max(Q(l['up']) for l in L2)
    print('merged %d shard files, %d new steps; global upper %.9f %% -> %.9f %% (%d leaves)' % (len(seen), n, 100 * float(U0), 100 * float(U1), len(L2)))
    json.dump(dict(before=str(U0), after=str(U1), new_steps=n, improved=U1 < U0, above_target=U1 > TARGET, shards=H),
              open(os.path.join(os.path.dirname(os.path.abspath(out)), 'merge056.json'), 'w'), indent=1)


def verify(state, rep):
    X = load_state(state)
    ib.OUT = Path(state).resolve()          # i_bins.replay() reads ib.OUT
    r = ib.replay()                          # exact: c6/c7 verify of every new certificate, no LP
    old = Q(5543060289477609, 25 * 10 ** 15)  # Group-I bound
    r['group_I_upper'] = str(old); r['improved'] = Q(r['upper_exact']) < old
    json.dump(r, open(rep, 'w'), indent=2); print(r)
    print('sup eta_port <= %s = %.9f %% (Group I %.9f %%)' % (r['upper_exact'], 100 * float(Q(r['upper_exact'])), 100 * float(old)))
    sys.exit(0 if Q(r['upper_exact']) <= old else 1)


def _sha(f):
    import hashlib
    return hashlib.sha256(open(f, 'rb').read()).hexdigest()


def verifyshards(state, d, g, ng, outd):
    import tempfile
    X = load_state(state); base, _ = leaves_of(X)
    os.makedirs(outd, exist_ok=True); bad = 0
    for f in sorted(Path(d).rglob('bb056_shard_*.json')):
        S = json.load(open(f)); assert S['nbins'] == NB
        if S['shard'] % ng != g: continue
        t = time.time()
        tmp = tempfile.NamedTemporaryFile('w', suffix='.json', delete=False)
        json.dump(dict(nbins=NB, steps=S['steps']), tmp); tmp.close()
        ib.OUT = Path(tmp.name)
        ib.start_leaves = lambda: [dict(l) for l in base]   # previous rounds' leaves (verified by their own rounds)
        try:
            r = ib.replay(); ok = True; err = ''
        except Exception as e:
            r = {}; ok = False; err = repr(e); bad += 1
        rep = dict(shard=S['shard'], sha256=_sha(f), steps=len(S['steps']), ok=ok, error=err,
                   certificates=r.get('certificates'), seconds=time.time() - t)
        json.dump(rep, open(os.path.join(outd, 'verify_shard_%d.json' % S['shard']), 'w'), indent=1)
        print(rep, flush=True)
        os.unlink(tmp.name)
    sys.exit(1 if bad else 0)


def checkreports(state, merged, repd):
    X = load_state(merged); L, _ = leaves_of(X)
    R = {}
    for f in Path(repd).rglob('verify_shard_*.json'):
        r = json.load(open(f)); R[r['shard']] = r
    M = json.load(open(os.path.join(os.path.dirname(os.path.abspath(merged)), 'merge056.json')))
    miss = [k for k, h in M['shards'].items() if int(k) not in R or not R[int(k)]['ok'] or R[int(k)]['sha256'] != h]
    U = max(Q(l['up']) for l in L); cert = sum(R[int(k)]['certificates'] or 0 for k in M['shards'] if int(k) in R)
    old = Q(5543060289477609, 25 * 10 ** 15)
    out = dict(shards=len(M['shards']), unverified=miss, certificates=cert, upper_exact=str(U),
               upper_percent=float(100 * U), group_I_upper=str(old), improved=U < old, leaves=len(L))
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(merged)), 'replay_056.json'), 'w'), indent=1)
    print(out)
    print('sup eta_port <= %s = %.9f %% (Group I %.9f %%), %d shards, %d not verified'
          % (out['upper_exact'], 100 * float(U), 100 * float(old), len(M['shards']), len(miss)))
    sys.exit(0 if not miss and U <= old else 1)


if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'plan': plan(sys.argv[2], int(sys.argv[3]), sys.argv[4])
    elif m == 'shard': shard(sys.argv[2], sys.argv[3], int(sys.argv[4]), float(sys.argv[5]), sys.argv[6])
    elif m == 'merge': merge(sys.argv[2], sys.argv[3], sys.argv[4])
    elif m == 'verify': verify(sys.argv[2], sys.argv[3])
    elif m == 'verifyshards': verifyshards(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6])
    elif m == 'checkreports': checkreports(sys.argv[2], sys.argv[3], sys.argv[4])
    else: sys.exit(__doc__)
