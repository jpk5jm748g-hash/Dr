#!/usr/bin/env python3
"""056 verify: usage NBINS=<nb> python3 verify.py
1) replays (no LP) every certificate of data/i_bins<nb>.json on top of the Group-I leaf set,
2) exit 0 iff the replay passes and the resulting exact bound is <= the Group-I bound 5543060289477609/25e15."""
import os, sys, json, subprocess
from fractions import Fraction as Q
here = os.path.dirname(os.path.abspath(__file__)); nb = os.environ.get('NBINS', '4')
r = subprocess.run([sys.executable, os.path.join(here, 'rtd', 'i_bins.py'), '--replay'], capture_output=True, text=True,
                   env=dict(os.environ, NBINS=nb))
print(r.stdout[-3000:], r.stderr[-3000:])
if r.returncode != 0:
    print('REPLAY FAILED: NOT CERTIFIED'); sys.exit(1)
rep = json.load(open(os.path.join(here, 'data', 'i_bins%s_replay.json' % nb)))
old = Q(5543060289477609, 25*10**15); U = Q(rep['upper_exact'])
print('NBINS=%s: %d new certificates replayed, %d steps, %d leaves; sup eta_port <= %s = %.9f %% (Group I: %.9f %%)'
      % (nb, rep['certificates'], rep['steps'], rep['leaves'], rep['upper_exact'], 100*float(U), 100*float(old)))
sys.exit(0 if U <= old else 1)
