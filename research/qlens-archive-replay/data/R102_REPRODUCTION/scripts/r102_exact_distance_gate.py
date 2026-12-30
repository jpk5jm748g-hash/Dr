#!/usr/bin/env python3
"""Exact Fraction reverse-triangle distance lower for reconstructed R95 spline field.
Only if the inherited certified continuous Q5500 upper U is accepted as verified.
"""
from pathlib import Path
from fractions import Fraction as F
import json
OUT=Path(__file__).resolve().parents[1]/'results'
w=json.loads((OUT/'R102_EXACT_WEAK_FIVE_MODE_CERTIFICATE.json').read_text())['outputs'][0]
assert w['global_target_ruled_out']
L=F(w['strict_global_eta_lower_V_m'])
U=F(11364924,10**12)
M=F(295027,500)
d=(L-U)/M
flo=F(2809,10**9) # 2.809e-6
assert d>flo>0
f={'new_array':w['new_file'],'sha256':w['sha256'],
 'exact_weak_residual_lower':str(L),'inherited_exact_continuum_Q5500_residual_upper':str(U),
 'inherited_operator_upper_M':str(M),'distance_lower_bound_strict':str(flo),
 'verified_exact_rational':True,
 'derivation':'||B(Qh-Q5500)|| >= eta(Qh)-eta(Q5500); ||B||<M',
 'original_R95_array_recovered':False,'continuous_Q5500_executed_to_spatial_grid':False}
(OUT/'R102_R95_EXACT_DISTANCE_GATE.json').write_text(json.dumps(f,indent=2)+'\n')
print('PASS distance >',flo,'V/m')
