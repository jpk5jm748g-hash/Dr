#!/usr/bin/env python3
"""Verdict for round10/128: merge the 8 segment certificates of the 0-1 MHz band.
Usage: verify.py <spec_dir> <logs_dir>
Checks (all must hold for PASS):
  1. eight band_sharp_XX.json files, 128 cells each, every cell has an ASD interval
     and a positive whitened rank margin;
  2. the cells cover the normalized band [0, 2*pi*1e6/w] in exact rational arithmetic
     (pi enclosed by rationals, w the binary64 carrier of the regenerated orbit certificate);
  3. the regenerated orbit certificates agree across shards.
Reported (not gating): the ASD envelope, comparison with the archived R32 values,
and the four pointwise R31 receiver enclosures of book Table 1.
"""
import sys, json, glob, os
from fractions import Fraction as F

spec, logs = sys.argv[1], sys.argv[2]
ok = True
def find(name):
    hits = sorted(glob.glob(os.path.join(logs, '**', name), recursive=True))
    return hits[0] if hits else None

# 3. orbit certificates
orbits = sorted(glob.glob(os.path.join(logs, '**', 'orbit_certificate_*.json'), recursive=True))
ob = [json.load(open(p)) for p in orbits]
print('orbit certificates found:', len(ob))
if not ob:
    print('FAIL: no regenerated orbit certificate'); ok = False
else:
    same = all(o == ob[0] for o in ob)
    print('orbit certificates identical across shards:', same); ok &= same
    ref = json.load(open(os.path.join(spec, 'ref', 'R31_orbit_certificate.json')))
    keys = sorted(set(ref) & set(ob[0]))
    diff = {k: (ref[k], ob[0][k]) for k in keys if ref[k] != ob[0][k]}
    print('orbit certificate entries differing from the archived R31 file:', diff if diff else 'none')

# 1. segment certificates
rows_all = []; segs = []
for j in range(8):
    p = find('band_sharp_%02d.json' % j)
    if p is None:
        print('FAIL: segment', j, 'missing'); ok = False; continue
    d = json.load(open(p)); segs.append(d)
    cells = d['cells']
    bad = [c['cell'] for c in cells if c['ASD_interval'] is None or not c['whitened_rank_margin_lower'] > 0]
    print('segment %d: %d cells, failed %d, ASD [%.9f, %.9f], max eta %.3e' % (
        j, len(cells), len(bad), min(c['ASD_interval'][0] for c in cells if c['ASD_interval']),
        max(c['ASD_interval'][1] for c in cells if c['ASD_interval']), max(c['eta'] for c in cells)))
    if len(cells) != 128 or bad: ok = False
    rows_all += cells

# 2. exact coverage of [0, XMAX]
if len(segs) == 8 and ob:
    PI_HI = F(314159265358979323846264338328, 10**29)  # > pi
    w = F(ob[0]['w_rad_s'])
    xmax = 2 * PI_HI * 10**6 / w
    last = None; cov = True
    for d in sorted(segs, key=lambda d: d['segment']):
        c = F(d['normalized_center']); h = F(d['normalized_halfwidth']); cov &= h > 0
        for a in d['cells']:
            lo = c + h * F(a['t_lo']); hi = c + h * F(a['t_hi']); cov &= hi > lo
            if last is None: cov &= lo <= 0
            else: cov &= lo <= last
            last = hi
    cov &= last >= xmax
    print('exact rational coverage of [0, 2*pi*1e6/w]:', cov); ok &= cov

if rows_all and all(c['ASD_interval'] for c in rows_all):
    lo = min(c['ASD_interval'][0] for c in rows_all); hi = max(c['ASD_interval'][1] for c in rows_all)
    rel = max((c['ASD_interval'][1] - c['ASD_interval'][0]) / c['ASD_interval'][0] for c in rows_all)
    print('ASD envelope over 0-1 MHz (fT m^-1 Hz^-1/2): [%.10f, %.10f]; max relative cell width %.4e' % (lo, hi, rel))
    print('min whitened rank margin: %.6f' % min(c['whitened_rank_margin_lower'] for c in rows_all))
    ref = json.load(open(os.path.join(spec, 'ref', 'R32_continuum_certificate.json')))
    print('archived R32 envelope:', ref['ASD_full_band'], ' difference:', lo - ref['ASD_full_band'][0], hi - ref['ASD_full_band'][1])
    dmax = 0.
    for j in range(8):
        r = json.load(open(os.path.join(spec, 'ref', 'sharp_%d.json' % j)))['cells']
        mine = [d for d in segs if d['segment'] == j]
        if mine:
            for a, b in zip(r, mine[0]['cells']):
                dmax = max(dmax, abs(a['ASD_interval'][0] - b['ASD_interval'][0]), abs(a['ASD_interval'][1] - b['ASD_interval'][1]))
    print('max |cell endpoint - archived endpoint|: %.3e' % dmax)

p = find('R31_receiver_certificate.json')
if p:
    book = {0.0: (2.801035, 2.812777), 1e3: (2.801037, 2.812780), 1e5: (2.825493, 2.837172), 1e6: (5.080512, 5.091879)}
    for r in json.load(open(p))['results']:
        iv = r.get('gradient_ASD_interval_fT')
        b = book.get(float(r['f_Hz']))
        print('R31 pointwise f=%g Hz: interval %s, book table %s, consistent with outward display rounding: %s' % (
            r['f_Hz'], iv, b, bool(iv and b and iv[0] >= b[0] - 1e-6 and iv[1] <= b[1] + 1e-6)))
else:
    print('R31 receiver certificate not found (reported only)')
print('VERDICT:', 'PASS' if ok else 'FAIL')
