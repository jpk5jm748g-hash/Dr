#!/usr/bin/env python3
"""117: floating cross-check (NOT part of the proof): the C integrand q117 (point mode) against the archive's own
formulas (reproduce_r8.layer_spectrum: Airy rc, 'total' channel, Bose factor, weights), at random points.
Usage: python3 check117.py <a117 dir> <q117 binary>"""
import sys, subprocess, numpy as np, math
sys.path.insert(0, sys.argv[1])
from reproduce_r6 import Q, HBAR, C, KBEV, EG, eps, occupation
from reproduce_r8 import gold
d = 150e-9; t = 3e-6; af = 4 * math.pi * (12e-6) ** 2 / 0.005 ** 2
pref = Q * Q / (4 * math.pi ** 2 * HBAR) * (1 - af)
def dens(e, v, ev):
    k0 = e * Q / (HBAR * C); eh, ec = eps(e); eb = gold(e)
    if ev: z0 = 1j * v / d; kp2 = k0 * k0 + (v / d) ** 2; w = v / d ** 2
    else: z0 = k0 * v; kp2 = k0 * k0 * (1 - v * v); w = k0 * k0 * v
    zh = np.sqrt(eh * k0 * k0 - kp2); zc = np.sqrt(ec * k0 * k0 - kp2 + 0j); zb = np.sqrt(eb * k0 * k0 - kp2)
    tot = 0
    for pol in 'sp':
        Y0 = z0; Yh = zh if pol == 's' else zh / eh; Yc = zc if pol == 's' else zc / ec; Yb = zb if pol == 's' else zb / eb
        rh = (Y0 - Yh) / (Y0 + Yh); r = (Y0 - Yc) / (Y0 + Yc); rb = (Yc - Yb) / (Yc + Yb)
        p = rb * np.exp(2j * zc * t); rc = (r + p) / (1 + r * p); den = abs(1 - rh * rc * np.exp(2j * z0 * d)) ** 2
        tot += 4 * rh.imag * rc.imag * np.exp(-2 * z0.imag * d) / den if ev else (1 - abs(rh) ** 2) * (1 - abs(rc) ** 2) / den
    bose = e * (occupation(e / (KBEV * 800)) - occupation(e / (KBEV * 300)))
    return pref * bose * w * tot
rng = np.random.default_rng(7); worst = 0
for i in range(300):
    ev = i % 2; e = rng.uniform(1e-3, 0.3599); v = rng.uniform(1e-3, 8 if ev else 1)
    ref = dens(e, v, ev)
    out = subprocess.run([sys.argv[2], 'p', repr(e), repr(e), repr(v), repr(v), str(ev)], capture_output=True, text=True).stdout.split()
    lo, hi = float(out[0]), float(out[1])
    rel = abs((lo + hi) / 2 - ref) / max(abs(ref), 1e-300)
    worst = max(worst, rel)
    if rel > 1e-6: print('MISMATCH', e, v, ev, ref, lo, hi)
print('max relative difference (float archive formula vs interval midpoint):', worst)
