#!/usr/bin/env python3
"""103 table: ratio (ring / straight bus) of int_0^T int_disk |E|^2 dA dt by mesh, source orientation and the two
unprinted parameters (source sd, sponge peak).  NUMERICAL EVIDENCE, NOT A PROOF.
usage: table103.py <dir>   -> prints the table, writes table103.json; exit 0 iff every planned (dx, pol) pair of
the reference configuration is present, including dx = 0.025 (the round-1 resolution requirement), and every run's
energy bookkeeping closes (source work = sponge loss + final energy within 1e-6 relative where recorded)."""
import sys, json, glob, os, math
rows = [json.load(open(f)) for f in glob.glob(os.path.join(sys.argv[1], '**', 'o103_*.json'), recursive=True)]
book = {(0.25, 'Ey'): 0.787552, (0.25, 'Ez'): 0.888663, (0.2, 'Ey'): 0.844151, (0.2, 'Ez'): 0.882156}   # Table 15
R = {}
for r in rows:
    R[(round(r['dx'], 6), r['pol'], r['src_sd'], r['sig_max'], r['ring'])] = r
cfgs = sorted({(k[2], k[3]) for k in R}); dxs = sorted({k[0] for k in R}, reverse=True)
out = dict(label='numerical evidence, not a proof', rows=[])
print('NUMERICAL EVIDENCE, NOT A PROOF.  ratio = int|E|^2 (ring) / int|E|^2 (straight bus), probe disk r = 0.85 at x = 3.5')
print('Table 15 (book): dx 0.25: Ey 0.787552 Ez 0.888663 ; dx 0.20: Ey 0.844151 Ez 0.882156')
for sd, sg in cfgs:
    print('-- source sd %g um, sponge peak %g' % (sd, sg))
    for pol in ['Ey', 'Ez']:
        seq = []
        for dx in dxs:
            a, b = R.get((dx, pol, sd, sg, 0)), R.get((dx, pol, sd, sg, 1))
            if not (a and b): continue
            q = b['observable'] / a['observable']; seq.append((dx, q))
            bk = book.get((dx, pol)); led = max(a.get('ledger_max_rel_defect', 0), b.get('ledger_max_rel_defect', 0))
            print('  %s dx=%-6g grid %-14s ratio %.6f%s' % (pol, dx, 'x'.join(map(str, b['grid'])), q, '   (book %.6f)' % bk if bk else ''))
            out['rows'].append(dict(src_sd=sd, sig_max=sg, pol=pol, dx=dx, ratio=q, grid=b['grid'], book=bk,
                                    work=[a['source_work'], b['source_work']], loss=[a['sponge_loss'], b['sponge_loss']], ledger_max=led))
        if len(seq) >= 3:
            (h1, q1), (h2, q2), (h3, q3) = seq[-3:]
            d1, d2 = q2 - q1, q3 - q2
            if d1 * d2 > 0 and abs(d2) < abs(d1):
                p = math.log(abs(d1 / d2)) / math.log(h1 / h2) if abs(h1 / h2 - h2 / h3) < 1e-9 else float('nan')
                print('  %s successive differences %.3e, %.3e (monotone, contracting)' % (pol, d1, d2))
            else:
                print('  %s successive differences %.3e, %.3e (not monotone-contracting: no extrapolation)' % (pol, d1, d2))
ref = (0.24, 24.0); need = [(dx, pol) for dx in [0.25, 0.2, 0.1, 0.05, 0.035, 0.025] for pol in ['Ey', 'Ez']]
miss = [(dx, pol) for dx, pol in need if not (R.get((dx, pol) + ref + (0,)) and R.get((dx, pol) + ref + (1,)))]
fin = [x for x in out['rows'] if x['dx'] == 0.025]
if fin:
    print('finest mesh dx = 0.025 (reference config):', ', '.join('%s %.6f' % (x['pol'], x['ratio']) for x in fin if (x['src_sd'], x['sig_max']) == ref))
spread = {}
for x in out['rows']:
    spread.setdefault((x['dx'], x['pol']), []).append(x['ratio'])
for k in sorted(spread, reverse=True):
    v = spread[k]
    if len(v) > 1: print('  sensitivity to the unprinted parameters at dx=%g %s: ratios in [%.6f, %.6f]' % (k[0], k[1], min(v), max(v)))
out['missing'] = miss
json.dump(out, open('table103.json', 'w'), indent=1)
bad = [x for x in out['rows'] if x['ledger_max'] > 1e-9]
if bad: print('energy ledger defect above 1e-9 in', len(bad), 'runs')
print('missing reference runs:', miss if miss else 'none')
sys.exit(0 if not miss and not bad else 1)
