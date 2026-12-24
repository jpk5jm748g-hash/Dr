#!/usr/bin/env python3
"""005 sharded: plan / merge / final verify for the s = 21/20 Q30 rows (a_r = 1/30), contours Omega_.01, Omega_.014.

  plan005.py init  <nshards> <out_plan.json>                      round-1 plan: every edge cut into equal arcs
  plan005.py next  <shard_dir> <nshards> <out_plan.json>           plan the uncovered gaps of every edge again
  plan005.py final <shard_dir> <expected_count>                    merge + verify; exit 0 iff BOTH contours certified

A shard json (q30s.py) certifies the arg-increment of det S on the arc [sa, s_reached] of one edge.  An edge is
complete when its pieces chain EXACTLY (float equality of the s-parameter, hence of the point z) from 0 to 1.
All shards of a contour must carry the same eig_sha256 (one congruence Y for the whole contour).
Winding W = round(theta/2pi), decided iff |theta - 2 pi W| + err < 0.99 pi; count = (lambda roots inside) + W."""
import sys, json, glob, os, math
AR = '1/30'
SCS = [x for x in os.environ.get('SCS', '21/20').split(',') if x]     # value scales: 21/20 (+5%), or '1,21/20' for the DR replay
REQUIRE_DR = os.environ.get('REQUIRE_DR', '0') == '1'
RADII = ['0.01', '0.014']
AS = 1 / 500
# Bordered-determinant windows (G3, q30d.py): on these top-edge arcs the explicit modes J (roots of lambda_j + h_s
# within 2.7e-3 of the edge) are kept in T; det T = prod_J (lambda_j + h_s) det S.  (r, edge) -> (s_a, s_b, LAMSTAR)
DEFL = {('0.01', 2): (0.55, 0.65, '1.0202915864086861'),
        ('0.014', 2): (0.45, 0.7, '1.0276479513995203,1.029564662779607,1.0335854831677216,1.033586868262599')}


def lamstar(r, e, a, b, sc='21/20'):
    if sc != '21/20': return ''
    w = DEFL.get((r, e))
    if w and w[0] <= a and b <= w[1]: return w[2]
    return ''


def split_windows(r, e, a, b, sc='21/20'):
    w = DEFL.get((r, e)) if sc == '21/20' else None; pts = [a, b]
    if w: pts = [a] + [x for x in w[:2] if a < x < b] + [b]
    return [(pts[i], pts[i + 1]) for i in range(len(pts) - 1)]


def corners(r):
    return [complex(-r, 1 - r), complex(r, 1 - r), complex(r, 1 + r), complex(-r, 1 + r), complex(-r, 1 - r)]


def explicit_darg(x):
    """Exact arg change of prod_J (lambda_j + h_s(z)) along the straight arc z(sa) -> z(s_reached) of a bordered
    shard: lambda_j + h = (z - zeta)(z - zeta')/(1 + a_s z).  Each factor's continuous arg change along a segment that
    avoids its zero is the principal angle of the end-point ratio.  Returns (darg, min distance of a zero to the arc)."""
    r = x['r']; cs = corners(r); A, B = cs[x['edge']], cs[x['edge'] + 1]   # same float corners/parametrisation as q30s.py
    zA = A + (B - A) * x['sa_req']; zB = A + (B - A) * x['sb']
    if x['sb'] >= 1.0: zB = B          # q30s.py ends every edge exactly at its corner
    try:
        import mpmath as mp
    except ImportError:                             # local smoke tests only; the workflows install mpmath
        import cmath; d = 0.0; dist = 1.0
        for ls in x.get('lamJ', []):
            lj = float(ls); bq = AS * (1 + lj); disc = cmath.sqrt(bq * bq - 4 * lj)
            for z0 in ((-bq + disc) / 2, (-bq - disc) / 2):
                d += cmath.phase((zB - z0) * (zA - z0).conjugate()); dist = min(dist, abs(z0 - zA), abs(z0 - zB))
            d -= cmath.phase((1 + AS * zB) * (1 + AS * zA).conjugate())
        print('WARNING: mpmath missing, float evaluation of the explicit arg change (smoke test only)')
        return d, dist
    mp.mp.dps = 50                                  # end points are floats (exact); a_s = 1/500 exact
    a_s = mp.mpf(1) / 500; ZA = mp.mpc(zA.real, zA.imag); ZB = mp.mpc(zB.real, zB.imag)
    d = mp.mpf(0); dist = 1.0
    for ls in x.get('lamJ', []):
        lj = mp.mpf(float(ls)); bq = a_s * (1 + lj); disc = mp.sqrt(mp.mpc(bq * bq - 4 * lj))
        for z0 in ((-bq + disc) / 2, (-bq - disc) / 2):
            d += mp.arg((ZB - z0) / (ZA - z0))
            t = max(0, min(1, mp.re((z0 - ZA) * mp.conj(ZB - ZA)) / max(abs(ZB - ZA) ** 2, mp.mpf(10) ** -300)))
            dist = min(dist, float(abs(z0 - (ZA + (ZB - ZA) * t))))
        d -= mp.arg((1 + a_s * ZB) / (1 + a_s * ZA))
    return float(d), dist


def load(d):
    out = []
    for f in glob.glob(os.path.join(d, '**', 'q30s_*.json'), recursive=True):
        x = json.load(open(f))
        if x['sc'] in SCS and x['ar'] == AR:
            x['_file'] = f; out.append(x)
    return out


def chains(pieces):
    """pieces: list of (sa, sb, x) with sb > sa.  Returns covered chains [(a, b, [x...])] (exact joints) sorted."""
    by = {}
    for a, b, x in pieces:
        if b <= a: continue
        if a not in by or b > by[a][0]: by[a] = (b, x)
    starts = sorted(by); used = set(); res = []
    for a0 in starts:
        if a0 in used: continue
        a, xs = a0, []
        while a in by and a not in used:
            used.add(a); b, x = by[a]; xs.append(x); a = b
        res.append((a0, a, xs))
    # merge chains that touch exactly (a later start equals an earlier end)
    res.sort(key=lambda c: c[0]); merged = []
    for c in res:
        if merged and merged[-1][1] == c[0]: merged[-1] = (merged[-1][0], c[1], merged[-1][2] + c[2])
        elif merged and c[1] <= merged[-1][1]: continue          # fully inside an earlier chain
        else: merged.append(c)
    return merged


def gaps_of(xs, r, e):
    ps = [(x['sa_req'], x['sb'], x) for x in xs if abs(x['r'] - float(r)) < 1e-15 and x['edge'] == e]
    ch = chains(ps); gaps = []; pos = 0.0
    for a, b, _ in ch:
        if a > pos: gaps.append((pos, a))
        pos = max(pos, b)
    if pos < 1.0: gaps.append((pos, 1.0))
    stuck = [x for x in xs if abs(x['r'] - float(r)) < 1e-15 and x['edge'] == e and x['stop'].startswith('step underflow')]
    return ch, gaps, stuck


def write_plan(arcs, nsh, out):
    # arcs: list of dict(sc, r, edge, sa, sb, lamstar) (sa, sb as repr strings); distribute round-robin over nsh shards
    shards = [[] for _ in range(nsh)]
    for i, a in enumerate(arcs): shards[i % nsh].append(a)
    shards = [s for s in shards if s]
    json.dump(dict(shards=shards), open(out, 'w'), indent=1)
    print('plan: %d arcs on %d shards -> %s' % (len(arcs), len(shards), out))
    # GitHub matrix output (shard indices)
    print('MATRIX=' + json.dumps(list(range(len(shards)))))
    return len(shards)


def cut(a, b, k):
    pts = [a] + [a + (b - a) * i / k for i in range(1, k)] + [b]
    return [(repr(pts[i]), repr(pts[i + 1])) for i in range(k)]


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'init':
        nsh = int(sys.argv[2]); per = max(1, nsh // (len(SCS) * len(RADII) * 4)); arcs = []
        for sc in SCS:
            for r in RADII:
                for e in range(4):
                    for a0, b0 in split_windows(r, e, 0.0, 1.0, sc):
                        k = max(1, round(per * (b0 - a0)))
                        for sa, sb in cut(a0, b0, k):
                            arcs.append(dict(sc=sc, r=r, edge=e, sa=sa, sb=sb, lamstar=lamstar(r, e, a0, b0, sc)))
        n = write_plan(arcs, nsh, sys.argv[3])
    elif mode == 'next':
        xall = load(sys.argv[2]); nsh = int(sys.argv[3]); G = []
        for sc in SCS:
            xs = [x for x in xall if x['sc'] == sc]
            for r in RADII:
                for e in range(4):
                    ch, gaps, stuck = gaps_of(xs, r, e)
                    for g in gaps:
                        for g2 in split_windows(r, e, *g, sc=sc): G.append((sc, r, e) + g2)
                    if stuck: print('sc=%s r=%s edge %d: step underflow reported at' % (sc, r, e), [x['stop'] for x in stuck])
        if not G:
            print('no gaps left'); json.dump(dict(shards=[]), open(sys.argv[4], 'w')); print('MATRIX=[]'); sys.exit(0)
        tot = sum(b - a for _, _, _, a, b in G); arcs = []
        budget = nsh
        for sc, r, e, a, b in G:
            k = max(1, int(budget * (b - a) / tot)) if len(G) < budget else 1
            for sa, sb in cut(a, b, k): arcs.append(dict(sc=sc, r=r, edge=e, sa=sa, sb=sb, lamstar=lamstar(r, e, a, b, sc)))
        print('gaps:', len(G), 'total length %.6f' % tot)
        write_plan(arcs, nsh, sys.argv[4])
    elif mode == 'final':
        xall = load(sys.argv[2]); expect = int(sys.argv[3]); allok = True; res = {}
        for sc in SCS:
          xs = [x for x in xall if x['sc'] == sc]
          for r in RADII:
            key = 'sc%s_r%s' % (sc, r)
            xr = [x for x in xs if abs(x['r'] - float(r)) < 1e-15]
            if REQUIRE_DR: xr = [x for x in xr if x.get('directed_rounding')]   # only directed-rounding arcs count
            hs = {x['eig_sha256'] for x in xr}
            ok = len(hs) == 1
            if not ok: print('%s: shards use %d different eigen-caches: NOT CERTIFIED' % (key, len(hs)))
            used = []
            for e in range(4):
                ch, gaps, stuck = gaps_of(xr, r, e)
                if gaps:
                    ok = False; print('%s edge %d: uncovered gaps %s' % (key, e, gaps[:6]))
                else:
                    used += ch[0][2]
            if not ok:
                allok = False; res[key] = dict(certified=False); print('%s: NOT CERTIFIED (contour incomplete)' % key); continue
            nl = {x['lambda_roots_inside'] for x in used}; assert len(nl) == 1, nl; nl = nl.pop()
            tot = 0.0; err = 0.0; nb = 0
            for x in used:
                tot += x['total_theta']; err += x['total_err']
                if x.get('deflated', 0):
                    d, dist = explicit_darg(x); nb += 1
                    assert dist > 1e-9, ('explicit zero on a bordered arc', x['_file'], dist)
                    tot -= d; err += 1e-9          # covers the 50-digit evaluation and the float subtraction
            print('%s: %d bordered arcs (explicit arg change subtracted)' % (key, nb))
            W = int(round(tot / (2 * math.pi))); dec = abs(tot - 2 * math.pi * W) + err < 0.99 * math.pi
            cert = dec and nl + W == expect
            if nb:
                try: import mpmath  # noqa: F401
                except ImportError: cert = False; print('%s: bordered arcs need mpmath for the explicit arg change: NOT CERTIFIED' % key)
            print('sc=%s ar=%s r=%s: %d arcs, %d segments, theta=%.9f, err=%.3e, W=%d (decided %s), lambda roots inside %d, '
                  'count=%d, max q=%.3f, max rho=%.2e, eig %s, directed rounding %s -> %s' % (sc, AR, r, len(used), sum(x['segments'] for x in used),
                  tot, err, W, dec, nl, nl + W, max(x['qmax'] for x in used), max(x['rhomax'] for x in used), hs.pop()[:16],
                  all(x.get('directed_rounding') for x in used),
                  'CERTIFIED: exactly %d natural poles in Omega_%s' % (expect, r) if cert else 'NOT CERTIFIED'))
            res[key] = dict(certified=cert, theta=tot, err=err, winding=W, decided=dec, lambda_roots_inside=nl, count=nl + W, arcs=len(used),
                            directed_rounding=all(x.get('directed_rounding') for x in used))
            allok &= cert
        json.dump(res, open(os.environ.get('MERGED', 'merged_005_sc21_20.json'), 'w'), indent=1)
        sys.exit(0 if allok else 1)
