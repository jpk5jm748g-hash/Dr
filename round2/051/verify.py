#!/usr/bin/env python3
"""051 verify / convergence table.  NUMERICAL EVIDENCE, NOT A PROOF.
  verify.py run <json>   : exit 0 iff the run finished, both shells have positive flux and the shell mismatch is
                           < 8 % (the author's own acceptance in open_flux.py).  Nothing else is claimed.
  verify.py table <dir>  : convergence table over resolutions (successive differences, observed order, Richardson
                           extrapolation of the inner flux at f = 1); requires resolution >= 44 to be present."""
import sys, json, glob, os, math
if sys.argv[1] == 'run':
    r = json.load(open(sys.argv[2]))['row']
    ok = min(r['inner']) > 0 and min(r['outer']) > 0 and max(r['relative_shell_flux_error']) < .08
    print('res %d: inner %s outer %s shell mismatch max %.4f -> %s (numerical evidence, not a proof)' %
          (r['resolution'], ['%.6f' % x for x in r['inner']], ['%.6f' % x for x in r['outer']], max(r['relative_shell_flux_error']), ok))
    sys.exit(0 if ok else 1)
rows = sorted((json.load(open(f))['row'] for f in glob.glob(os.path.join(sys.argv[2], '**', 'fdtd051_res*.json'), recursive=True)),
              key=lambda r: r['resolution'])
rows = [r for r in rows if r['resolution'] >= 12]
print('NUMERICAL EVIDENCE, NOT A PROOF. Inner-shell flux by resolution (PML .85, clearance .55, after 85):')
fr = rows[0]['frequency']
print('res   ' + '  '.join('f=%.3f' % f for f in fr) + '   max shell mismatch')
for r in rows:
    print('%4d  ' % r['resolution'] + '  '.join('%.6f' % x for x in r['inner']) + '   %.4f' % max(r['relative_shell_flux_error']))
k = fr.index(min(fr, key=lambda f: abs(f-1)))
P = [(r['resolution'], r['inner'][k]) for r in rows]
table = dict(label='numerical evidence, not a proof', resolutions=[p[0] for p in P], inner_f1=[p[1] for p in P])
if len(P) >= 3:
    (r1, a), (r2, b), (r3, c) = P[-3:]
    if (b-a)*(c-b) > 0 and abs(c-b) > 0:
        # observed order for non-uniform ratios: solve |b-a|/|c-b| = (r1^-p - r2^-p)/(r2^-p - r3^-p) by bisection
        g = lambda p: (r1**-p - r2**-p)/(r2**-p - r3**-p) - (b-a)/(c-b)
        lo, hi = 0.1, 8.
        if g(lo)*g(hi) < 0:
            for _ in range(200):
                m = (lo+hi)/2
                if g(lo)*g(m) <= 0: hi = m
                else: lo = m
            p = (lo+hi)/2; Cc = (c-b)/(r3**-p - r2**-p); ext = c - Cc*r3**-p
            table.update(observed_order=p, richardson_inner_f1=ext, rel_change_last=abs(c-b)/abs(c))
            print('observed order %.3f, Richardson inner flux at f=1: %.6f (last relative change %.3e)' % (p, ext, abs(c-b)/abs(c)))
    else:
        print('successive differences not monotone: no Richardson estimate')
json.dump(table, open('convergence_051.json', 'w'), indent=1)
ok = any(r['resolution'] >= 44 for r in rows)
print('resolution >= 44 present:', ok); sys.exit(0 if ok else 1)
