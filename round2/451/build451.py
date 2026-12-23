#!/usr/bin/env python3
"""451: export the author's parked-support mooring model (a451/mooring_v8.py, nonlinear_v5.setup(0), broadband_v4.spec,
seed 121; files copied unchanged into a451/) for the validated-trajectory certificate.
usage: build451.py <APD_s> <Hs_m> <pretension_N> <out.txt>
The third coordinate of the reduced model has zero forcing, zero initial state and no line force (lines() uses
q0, q1 only), so it stays identically zero and is dropped together with its radiation states."""
import sys, os, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, 'a451'))
try:
    import numba  # noqa: F401
except ImportError:                                    # local smoke tests only: no-op njit
    import types; m = types.ModuleType('numba'); m.njit = lambda *a, **k: (a[0] if a and callable(a[0]) else (lambda f: f)); sys.modules['numba'] = m
import nonlinear_v5 as nv
from broadband_v4 import spec
T0p, Hs, pret, out = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
f, F, M, K, a, weights, om, ga, idx = nv.setup(0)
S = spec(f, T0p, Hs); rng = np.random.default_rng(121)
amp = np.sqrt(S) * (rng.standard_normal(len(f)) + 1j * rng.standard_normal(len(f)))   # exactly as mooring_v8.main
c = F * amp                                            # F_i(t) = Re sum_k c_ik exp(-2 pi i f_k t)
mt = (M + nv.Mr)[:2]; d = (nv.D + nv.Dr)[:2]; sel = idx < 2
with open(out, 'w') as o:
    o.write('%d %d\n' % (int(sel.sum()), len(f)))
    o.write(' '.join(repr(float(x)) for x in [mt[0], mt[1], d[0], d[1], K[0], K[1], a, pret, 1e6]) + '\n')
    for k in range(len(f)):
        o.write('%r %r %r %r %r\n' % (float(f[k]), float(c[0, k].real), float(c[0, k].imag), float(c[1, k].real), float(c[1, k].imag)))
    for w_, o_, g_, i_ in zip(weights[sel], om[sel], ga[sel], idx[sel]):
        o.write('%r %r %r %d\n' % (float(w_), float(o_), float(g_), int(i_)))
print('model: %d radiation states (idx 0/1), %d frequencies, M+Mr = %s, D+Dr = %s, K = %s, a = %g, pretension %g N -> %s'
      % (int(sel.sum()), len(f), mt, d, K[:2], a, pret, out))
