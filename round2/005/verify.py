#!/usr/bin/env python3
"""005 merge/verify: usage verify.py <sc> <ar> <r> <expected_count> <dir>
Collects the q30.py shard jsons of one (sc, ar, r) contour, checks that for every edge 0..3 the shard ranges
[sa, sb] chain exactly from 0 to 1, sums the certified arg-increments and error bounds, and computes
winding W = round(theta/2pi) with |theta - 2pi W| + err < 0.99 pi (as in q30.py).  count = (lambda roots inside) + W.
Exit 0 iff the contour is complete, the winding is decided, and count == expected_count."""
import sys, json, glob, os, math
sc, ar, r, expect, d = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
rs = []
for f in glob.glob(os.path.join(d, '**', 'q30_*.json'), recursive=True):
    x = json.load(open(f))
    if x['sc'] == sc and x['ar'] == ar and abs(x['r'] - r) < 1e-15 and x['edge'] >= 0:
        rs.append(x)
ok = True
for e in range(4):
    segs = sorted((x['sa'], x['sb']) for x in rs if x['edge'] == e)
    pos = 0.0
    for a, b in segs:
        if a != pos: break
        pos = b
    if pos != 1.0:
        print('edge', e, 'incomplete: shards', segs); ok = False
if not ok:
    print('NOT CERTIFIED: contour incomplete'); sys.exit(1)
nl = {x['lambda_roots_inside'] for x in rs}
assert len(nl) == 1, nl
nl = nl.pop()
tot = sum(x['total_theta'] for x in rs); err = sum(x['total_err'] for x in rs)
W = int(round(tot / (2*math.pi)))
decided = abs(tot - 2*math.pi*W) + err < math.pi*0.99
print('sc=%s ar=%s r=%g: shards %d, theta=%.9f, err=%.3e, W=%d (decided %s), lambda roots inside %d, count=%d, '
      'max q=%.3f, max rho=%.2e, E1<=%.3e, E2<=%.3e' % (sc, ar, r, len(rs), tot, err, W, decided, nl, nl+W,
      max(x['qmax'] for x in rs), max(x['rhomax'] for x in rs), max(x['E1'] for x in rs), max(x['E2'] for x in rs)))
json.dump(dict(sc=sc, ar=ar, r=r, theta=tot, err=err, winding=W, decided=decided, lambda_roots_inside=nl, count=nl+W),
          open('merged_005_sc%s_r%g.json' % (sc.replace('/', '_'), r), 'w'), indent=1)
if decided and nl + W == expect:
    print('CERTIFIED: exactly %d natural poles in Omega_%g' % (expect, r)); sys.exit(0)
print('NOT CERTIFIED (expected %d)' % expect); sys.exit(1)
