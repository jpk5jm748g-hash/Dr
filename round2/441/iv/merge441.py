#!/usr/bin/env python3
"""441 point grid merge: for every T with both halves (pos at C-, neg at C+) run f441i.py and collect the enclosures.
usage: merge441.py RESULTS_DIR T1 T2 ...   exit 0 iff every listed T is certified.
These are POINT certificates on a grid; they do not cover the continuum between grid points (see README)."""
import sys, os, json, glob, shutil, subprocess, tempfile
here = os.path.dirname(os.path.abspath(__file__)); res = sys.argv[1]; Ts = sys.argv[2:]; table = {}; ok = True
for T in Ts:
    fp = glob.glob(res + '/**/d441i_pos_T%s.json' % T, recursive=True); fn = glob.glob(res + '/**/d441i_neg_T%s.json' % T, recursive=True)
    if not fp or not fn: print('T=%s: missing half (pos %d, neg %d): NOT CERTIFIED' % (T, len(fp), len(fn))); ok = False; continue
    P, M = json.load(open(fp[0])), json.load(open(fn[0]))
    if not (P['ok'] and M['ok']): print('T=%s: a sign certificate failed' % T); ok = False; continue
    w = tempfile.mkdtemp()
    for f in glob.glob(here + '/*.py'): shutil.copy(f, w)
    shutil.copy(fp[0], os.path.join(w, 'd441i_pos.json')); shutil.copy(fn[0], os.path.join(w, 'd441i_neg.json'))
    r = subprocess.run([sys.executable, 'f441i.py'], cwd=w, env=dict(os.environ, T441=T), capture_output=True, text=True)
    print(r.stdout.strip()); 
    if r.returncode: print(r.stderr[-2000:]); ok = False; continue
    table[T] = json.load(open(os.path.join(w, 'f441i_T%s.json' % T)))
    print('T=%s K: max core |E| in [%.3f, %.3f] V/m CERTIFIED (point)' % (T, float(table[T]['Emax'][0]), float(table[T]['Emax'][1])))
json.dump(dict(label='point certificates on a grid (not a band)', points=table), open('grid_441.json', 'w'), indent=1)
print('ALL GRID POINTS CERTIFIED' if ok else 'NOT ALL CERTIFIED'); sys.exit(0 if ok else 1)
