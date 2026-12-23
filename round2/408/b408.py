#!/usr/bin/env python3
"""408: continuous geometry-box cover for the incremental twist benefit (combined minus conductive-only design) at
the R9 common control (12 kg/s, return 330.4 K, evaporation 326.525 K), uncertainty COMMON to both designs:
  geometry factors (grout, enhancement, drag) in [0.995, 1.005]^3 (the round-1 corners, now the whole box),
  EOS scalars x [1-e, 1+e] and pinch/bubble temperatures +-t at their adverse endpoints (round-1 Proposition):
  case 'tight' e = 1e-4, t = 0.01 K;  case 'wide' e = 1e-3, t = 0.05 K.
For a sub-box Q, the archived FlowModel is built with interval hydraulic parameters over Q for each design; its
thermal state is the author's approximate response at the centre of Q (s.MODES scaled to the centre) plus the
author's a posteriori residual majorant, which covers every geometry in Q.  inc() (round-1 t408_common.inc, the R9
active-pinch argument) then gives a lower bound of the increment valid on all of Q.  Branch-and-bound: split a box
into 8 children until its bound >= GOAL.  The covered root is [0.99499, 1.00501]^3 (contains the +-0.5 % box).

  b408.py plan   <state.json|-> <nshards> <plan.json>
  b408.py shard  <plan.json> <idx> <deadline_s> <out.json>
  b408.py merge  <state.json|-> <shard_dir> <out_state.json>
  b408.py final  <state.json>                 exit 0 iff both covers are complete and every leaf bound > 0
Env: GOAL (default 6.5 W), INIT_LEVEL (default 2: 64 root boxes per case)."""
import sys, os, json, time, itertools
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(1, os.path.join(here, 'code'))
import numpy as np
from r8_global import *                       # archive R12 code: FlowModel, s (study), iv, lo, hi, add, sub, mul, div, mean, D, DUMMY
dg = np.load(D / 'r3_frozen_dg.npy'); c = np.load(D / 'r9_cycles.npz'); o = np.load(D / 'r7_orc_cells.npz')
BASE = dict(s.MODES)
A0, W0 = 0.99499, 0.01002
CASES = {'tight': (1e-4, .01), 'wide': (1e-3, .05)}
GOAL = float(os.environ.get('GOAL', '6.5'))
m_, x_, te_ = 12., 330.4, 326.525


def P(v, e): return mul(iv(v), (lo(1 - e), hi(1 + e)))


def inc(gbox, e, t, kerr=0.):
    """round-1 t408_common.inc with absolute geometry-factor intervals gbox (applied to BOTH designs)."""
    m, x, te = m_, x_, te_
    def params(mode): return [(float(lo(a * l)), float(hi(a * u))) for a, (l, u) in zip(BASE[mode], gbox)]
    a = FlowModel(m, m, 'conductive', dg, DUMMY, params('conductive'), kerr); b = FlowModel(m, m, 'combined', dg, DUMMY, params('combined'), kerr)
    if not (a.valid and b.valid): return None
    dpw = sub(b.pw, a.pw)
    H = lambda M: add(mul(M.A, sub(iv(348.15), iv(x))), M.ph); H0, H1 = H(a), H(b); dh = sub(H1, H0)
    th0 = add(iv(x), div(H0, a.C)); th1 = add(iv(x), div(H1, b.C))
    j = int(np.argmin(abs(c['te'] - te))); te = c['te'][j]
    k = int(np.searchsorted(o['Thi'], te))
    bt = add(iv(c['bt'][j]), (-t, t)); den = P(c['denom'][j], e); qin1 = P(c['qin'][j][1], e)[1]
    g_ = sub(mul(add(iv(s.ETA_G), iv(s.FAN)), P(c['wt'][j][0], e) if np.ndim(c['wt'][j]) == 0 else mul(tuple(c['wt'][j]), (lo(1 - e), hi(1 + e)))),
             mul(add(div(iv(1.), iv(s.ETA_M)), iv(s.FAN)), mul(tuple(c['wp'][j]), (lo(1 - e), hi(1 + e)))))
    if not g_[0] > 0: return None
    n0 = mul(a.C, sub(sub((th0[0][:, None], th0[1][:, None]), iv(s.DTMIN)), bt))
    cap0lo = div(n0, den)[0]
    hcap0 = div(H0, (lo(c['qin'][j][0] * (1 - e)), qin1))[0]
    if not cap0lo.min() > 0: return None
    bub = div(mul(b.C, sub(sub(th1, iv(s.DTMIN)), (te - t, te + t))), P(o['dlo'][k], e))[1]
    eligible = cap0lo <= bub[:, None]; cold = hcap0 <= bub
    Dmax = np.max(np.where(eligible, den[1][None, :], 0.), axis=1); Dmax = np.maximum(Dmax, np.where(cold, qin1, 0.))
    if not Dmax.min() > 0: return None
    slope = sub(div(iv(g_[0]), iv(Dmax)), iv(s.FAN)); gain = sub(mul(iv(slope[0]), iv(dh[0])), dpw)[0]
    return float(mean(iv(gain))[0])


def ends(L, i):
    while L > 0 and i % 2 == 0: L -= 1; i //= 2        # canonical (L, i): shared endpoints are the same float
    return A0 + W0 * i / 2 ** L


def box_of(L, ix, iy, iz): return [(ends(L, q), ends(L, q + 1)) for q in (ix, iy, iz)]


def bound(case, L, ix, iy, iz):
    gb = box_of(L, ix, iy, iz); ctr = [(l + u) / 2 for l, u in gb]
    s.MODES = {k: tuple(a * f for a, f in zip(v, ctr)) for k, v in BASE.items()}; s.response.cache_clear()
    e, t = CASES[case]
    try: r = inc(gb, e, t)
    except AssertionError: r = None
    s.MODES = dict(BASE); s.response.cache_clear()
    return r


def kids(L, ix, iy, iz): return [(L + 1, 2 * ix + a, 2 * iy + b, 2 * iz + d) for a, b, d in itertools.product((0, 1), repeat=3)]


def load(p): return json.load(open(p)) if p != '-' and os.path.exists(p) else dict(leaves=[])


def plan(state, nsh, out):
    S = load(state); L0 = int(os.environ.get('INIT_LEVEL', '2'))
    if not S['leaves']:
        todo = [dict(case=cs, node=[L0, i, j, k], lb=None) for cs in CASES for i in range(2 ** L0) for j in range(2 ** L0) for k in range(2 ** L0)]
        S = dict(leaves=todo)
    open_ = [l for l in S['leaves'] if l['lb'] is None or l['lb'] < GOAL]
    open_.sort(key=lambda l: (l['lb'] is not None, l['lb'] if l['lb'] is not None else 0))
    sh = [[] for _ in range(nsh)]
    for i, l in enumerate(open_): sh[i % nsh].append(l)
    sh = [x for x in sh if x]
    json.dump(dict(goal=GOAL, shards=sh), open(out, 'w'), indent=0)
    print('plan: %d leaves, %d open (bound < %.3f W) on %d shards' % (len(S['leaves']), len(open_), GOAL, len(sh)))
    print('MATRIX=' + json.dumps(list(range(len(sh)))))


def shard(planf, idx, deadline, out):
    t0 = time.time(); P_ = json.load(open(planf)); work = [dict(l) for l in P_['shards'][idx]]
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    roots = [dict(case=l['case'], node=l['node']) for l in work]
    done = []; queue = list(work); nb = 0
    def save(reason):
        json.dump(dict(shard=idx, roots=roots, leaves=done + queue, stop=reason, boxes=nb, seconds=time.time() - t0), open(out, 'w'))
    while queue:
        if time.time() - t0 > deadline: save('deadline'); break
        l = queue.pop()                                    # depth-first: leaves complete progressively
        if l['lb'] is None:
            l['lb'] = bound(l['case'], *l['node']); nb += 1
            if l['lb'] is None: l['lb'] = -1e300           # model invalid/assertion: must be split
        if l['lb'] >= GOAL or l['node'][0] >= 14: done.append(l); continue
        for ch in kids(*l['node']): queue.append(dict(case=l['case'], node=list(ch), lb=None))
        if nb % 200 == 0: save('running')
    else:
        save('complete')
    lbs = [l['lb'] for l in done + queue if l['lb'] is not None]
    print('shard %d: %d boxes evaluated, %d leaves, open %d, min bound %s, %.0fs' % (idx, nb, len(done) + len(queue), len(queue),
          min(lbs) if lbs else None, time.time() - t0))


def merge(state, d, out):
    import glob
    S = load(state); leaves = {(l['case'], tuple(l['node'])): l for l in S['leaves']}
    for f in sorted(glob.glob(os.path.join(d, '**', 'b408_shard_*.json'), recursive=True)):
        X = json.load(open(f))
        for r in X['roots']: leaves.pop((r['case'], tuple(r['node'])), None)
        for l in X['leaves']: leaves[(l['case'], tuple(l['node']))] = l
    json.dump(dict(leaves=list(leaves.values())), open(out, 'w'))
    report(dict(leaves=list(leaves.values())))
    op = [l for l in leaves.values() if (l['lb'] is None or l['lb'] < GOAL) and l['node'][0] < 14]
    json.dump(dict(open=len(op), leaves=len(leaves)), open(os.path.join(os.path.dirname(os.path.abspath(out)), 'merge408.json'), 'w'))
    print('open leaves (bound < GOAL, refinable):', len(op))


def covered(case, node, have, depth=0):
    if (case, node) in have: return True
    if node[0] >= 16: return False
    return all(covered(case, ch, have) for ch in kids(*node))


def report(S):
    ok = True
    for cs in CASES:
        ls = [l for l in S['leaves'] if l['case'] == cs]
        have = {(cs, tuple(l['node'])) for l in ls}
        L0 = min((l['node'][0] for l in ls), default=0)
        cov = covered(cs, (0, 0, 0, 0), have)
        vol = sum(8.0 ** -l['node'][0] for l in ls)
        lbs = [l['lb'] for l in ls if l['lb'] is not None]
        mn = min(lbs) if len(lbs) == len(ls) and ls else None
        print('case %-5s: %d leaves, exact tiling of the root box: %s (volume %.15f), all evaluated: %s, certified min increment %s W' %
              (cs, len(ls), cov, vol, len(lbs) == len(ls), ('%.6f' % mn) if mn is not None else 'n/a'))
        ok &= cov and mn is not None and mn > 0
    return ok


if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'plan': plan(sys.argv[2], int(sys.argv[3]), sys.argv[4])
    elif m == 'shard': shard(sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), sys.argv[5])
    elif m == 'merge': merge(sys.argv[2], sys.argv[3], sys.argv[4])
    elif m == 'final':
        ok = report(load(sys.argv[2]))
        print('CERTIFIED: increment > 0 on the whole common geometry box for both EOS/T boxes (min above)' if ok else 'NOT CERTIFIED')
        sys.exit(0 if ok else 1)
    elif m == 'one':                               # smoke: bound of one node
        print(bound(sys.argv[2], *map(int, sys.argv[3:7])))
