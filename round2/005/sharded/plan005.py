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
SC, AR = '21/20', '1/30'
RADII = ['0.01', '0.014']


def load(d):
    out = []
    for f in glob.glob(os.path.join(d, '**', 'q30s_*.json'), recursive=True):
        x = json.load(open(f))
        if x['sc'] == SC and x['ar'] == AR:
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
    # arcs: list of dict(r, edge, sa, sb) (sa, sb as repr strings); distribute round-robin over nsh shards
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
        nsh = int(sys.argv[2]); per = max(1, nsh // (len(RADII) * 4)); arcs = []
        for r in RADII:
            for e in range(4):
                for sa, sb in cut(0.0, 1.0, per): arcs.append(dict(r=r, edge=e, sa=sa, sb=sb))
        n = write_plan(arcs, nsh, sys.argv[3])
    elif mode == 'next':
        xs = load(sys.argv[2]); nsh = int(sys.argv[3]); G = []
        for r in RADII:
            for e in range(4):
                ch, gaps, stuck = gaps_of(xs, r, e)
                for g in gaps: G.append((r, e) + g)
                if stuck: print('r=%s edge %d: step underflow reported at' % (r, e), [x['stop'] for x in stuck])
        if not G:
            print('no gaps left'); json.dump(dict(shards=[]), open(sys.argv[4], 'w')); print('MATRIX=[]'); sys.exit(0)
        tot = sum(b - a for _, _, a, b in G); arcs = []
        budget = nsh
        for r, e, a, b in G:
            k = max(1, int(budget * (b - a) / tot)) if len(G) < budget else 1
            for sa, sb in cut(a, b, k): arcs.append(dict(r=r, edge=e, sa=sa, sb=sb))
        print('gaps:', len(G), 'total length %.6f' % tot)
        write_plan(arcs, nsh, sys.argv[4])
    elif mode == 'final':
        xs = load(sys.argv[2]); expect = int(sys.argv[3]); allok = True; res = {}
        for r in RADII:
            xr = [x for x in xs if abs(x['r'] - float(r)) < 1e-15]
            hs = {x['eig_sha256'] for x in xr}
            ok = len(hs) == 1
            if not ok: print('r=%s: shards use %d different eigen-caches: NOT CERTIFIED' % (r, len(hs)))
            used = []
            for e in range(4):
                ch, gaps, stuck = gaps_of(xr, r, e)
                if gaps:
                    ok = False; print('r=%s edge %d: uncovered gaps %s' % (r, e, gaps[:6]))
                else:
                    used += ch[0][2]
            if not ok:
                allok = False; res[r] = dict(certified=False); print('r=%s: NOT CERTIFIED (contour incomplete)' % r); continue
            nl = {x['lambda_roots_inside'] for x in used}; assert len(nl) == 1, nl; nl = nl.pop()
            tot = sum(x['total_theta'] for x in used); err = sum(x['total_err'] for x in used)
            W = int(round(tot / (2 * math.pi))); dec = abs(tot - 2 * math.pi * W) + err < 0.99 * math.pi
            cert = dec and nl + W == expect
            print('sc=%s ar=%s r=%s: %d arcs, %d segments, theta=%.9f, err=%.3e, W=%d (decided %s), lambda roots inside %d, '
                  'count=%d, max q=%.3f, max rho=%.2e, eig %s -> %s' % (SC, AR, r, len(used), sum(x['segments'] for x in used),
                  tot, err, W, dec, nl, nl + W, max(x['qmax'] for x in used), max(x['rhomax'] for x in used), hs.pop()[:16],
                  'CERTIFIED: exactly %d natural poles in Omega_%s' % (expect, r) if cert else 'NOT CERTIFIED'))
            res[r] = dict(certified=cert, theta=tot, err=err, winding=W, decided=dec, lambda_roots_inside=nl, count=nl + W, arcs=len(used))
            allok &= cert
        json.dump(res, open('merged_005_sc21_20.json', 'w'), indent=1)
        sys.exit(0 if allok else 1)
