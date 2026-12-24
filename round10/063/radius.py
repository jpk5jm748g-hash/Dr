#!/usr/bin/env python3
"""round10/063: sharp maximal threshold-drift radius of the R04 storage-guard/write test.

Book p. 7340 (R04, Table 11): bisection in r04_aging.py certifies the guard at 24.234 mV and
states that 24.242 mV "is not certified by that test".  The exact criterion is

  for all V in [0.309,0.311] V, T in [273,350] K, w in [0.391,0.395] V, with a=0.19 V', l=0.20 V'
  at the same V:   H(r) > 0,  Wd(r) > 0,  Wu(r) > 0,  t(r) = C (V-a+2 delta)(1/Wd+1/Wu) < 100 ns,

with the archived device law fd of transport.py (unchanged, imported).  H, Wd, Wu are strictly
decreasing and t strictly increasing in r (fd is decreasing in its threshold argument), so the set
of admissible r is an interval [0, r*).  This program brackets r*:
  mode lower:  largest r on a 1 nV dyadic grid for which every (V,T,w) box of an adaptive cover
               passes in mpmath interval arithmetic  =>  r* > r_lo (rigorous);
  mode upper:  smallest r on the grid at which one explicit point (V,T,w), evaluated as a thin
               interval, violates an inequality (upper endpoint <= 0, or lower endpoint of t >= 100 ns)
               =>  r* <= r_hi (rigorous, exact counterexample to the uniform criterion).
Usage: radius.py <code_dir> <out_json> lower|upper [deadline_seconds]
"""
import sys, json, time, itertools
code, out, mode = sys.argv[1], sys.argv[2], sys.argv[3]
deadline = time.time() + (float(sys.argv[4]) if len(sys.argv) > 4 else 840)
sys.path.insert(0, code)
from transport import fd, iv, I, Z, U, axi, vi, ni, ci, ai, pos  # archived model, unchanged

e = I('.0007'); delta = I('.001'); k = I('5e-9'); TMAX = I('1e-7')

def quantities(V, T, w, r):
    a = I('.19') * V; l = I('.2') * V
    jm = lambda g, lo, d, A=ai: fd(g, lo, d, T, A, r)
    jp = lambda g, lo, d, A=ai: fd(g, lo, d, T, A, -r)
    off = axi * T / I(300) * iv.exp((-vi + r) / (ni * U(T)))
    H = jm(V - l, Z, a) - jp(l, Z, V - a) - off - k
    Wd = jm(w, e, a - e, axi) - jp(V, Z, V - a) - k
    Wu = jm(V - l, Z, a) + jm(w, V - a, a - e, axi) - jp(l, Z, V - a) - k
    return H, Wd, Wu, V - a + 2 * delta

def box_passes(V, T, w, r, depth=0, stats=None):
    H, Wd, Wu, g = quantities(V, T, w, r)
    if all(pos(q) for q in (H, Wd, Wu)):
        t = ci * g * (1 / Wd + 1 / Wu)
        if t.b < TMAX.a:
            if stats is not None: stats['boxes'] += 1
            return True
    if depth >= 30 or time.time() > deadline:
        return False
    # split the widest coordinate relative to its full range
    wid = [float(V.b - V.a) / 0.002, float(T.b - T.a) / 77, float(w.b - w.a) / 0.004]
    i = max(range(3), key=lambda j: wid[j])
    X = [V, T, w][i]; m = (X.a + X.b) / 2
    parts = [iv.mpf([X.a, m]), iv.mpf([m, X.b])]
    for P in parts:
        args = [V, T, w]; args[i] = P
        if not box_passes(*args, r, depth + 1, stats):
            return False
    return True

def all_pass(r, stats):
    V = iv.mpf(['.309', '.311']); w = iv.mpf(['.391', '.395'])
    for i in range(273 * 8, 350 * 8):
        T = iv.mpf([str(i / 8), str((i + 1) / 8)])
        if not box_passes(V, T, w, r, 0, stats):
            stats['first_failing_T_bin'] = [i / 8, (i + 1) / 8]
            return False
    return True

def point_violates(V, T, w, r):
    H, Wd, Wu, g = quantities(V, T, w, r)
    for name, q in (('H', H), ('Wd', Wd), ('Wu', Wu)):
        if q.b <= 0: return name
    if pos(Wd) and pos(Wu):
        t = ci * g * (1 / Wd + 1 / Wu)
        if t.a >= TMAX.b: return 't>=100ns'
    return None

def points():
    Vs = ['.309', '.310', '.311']; ws = ['.391', '.393', '.395']
    Ts = [str(273 + j / 4) for j in range(0, 77 * 4 + 1, 4)] + ['273', '273.125', '349.875', '350']
    return [(I(a), I(b), I(c)) for a, b, c in itertools.product(Vs, sorted(set(Ts), key=float), ws)]

res = {'mode': mode, 'grid_V': 1e-9}
t0 = time.time()
if mode == 'lower':
    lo, hi = 24234000, 24800000          # in nV; lo is the archived passing radius
    st = {'boxes': 0}
    res['archived_lo_passes'] = all_pass(I(lo) / I(10**9), st)
    while hi - lo > 1 and time.time() < deadline:
        m = (lo + hi) // 2; st = {'boxes': 0}
        if all_pass(I(m) / I(10**9), st): lo = m; res['boxes_at_lo'] = st['boxes']
        else: hi = m; res['fail_info_at_hi'] = st
        res.update(r_lo_nV=lo, r_hi_test_nV=hi, elapsed=time.time() - t0)
        json.dump(res, open(out, 'w'), indent=1)
    res['complete'] = hi - lo <= 1
else:
    pts = points()
    # coarse scan for the most critical point, then bisection at that point
    lo, hi = 24000000, 40000000
    def any_violation(r):
        for p in pts:
            v = point_violates(*p, r)
            if v: return p + (v,)
        return None
    assert any_violation(I(hi) / I(10**9)) is not None
    crit = None
    while hi - lo > 1 and time.time() < deadline:
        m = (lo + hi) // 2; p = any_violation(I(m) / I(10**9))
        if p is None: lo = m
        else: hi = m; crit = p
        res.update(r_hi_nV=hi, no_point_violation_below_nV=lo, elapsed=time.time() - t0,
                   critical_point={'V': str(crit[0]) if crit else None, 'T': str(crit[1]) if crit else None, 'w': str(crit[2]) if crit else None, 'violated': crit[3] if crit else None})
        json.dump(res, open(out, 'w'), indent=1)
    res['complete'] = hi - lo <= 1
res['elapsed'] = time.time() - t0
json.dump(res, open(out, 'w'), indent=1); print(json.dumps(res, indent=1))
