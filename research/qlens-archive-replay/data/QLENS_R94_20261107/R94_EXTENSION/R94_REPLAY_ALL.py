#!/usr/bin/env python3
"""Reproduce Q-LENS R94 exact local certificates from an unpacked R94 ZIP.
Run: python R94_EXTENSION/R94_REPLAY_ALL.py [--full]
Without --full the existing frozen arrays are audited. --full rebuilds both
finite-dimensional arrays before their independent exact-rational replay.
No --full mode numerically evaluates the 4659/5500-step CONTINUOUS Chebyshev
operator; those are exact symbolic expressions only.
"""
from pathlib import Path
import subprocess,sys,hashlib,json
ROOT=Path(__file__).resolve().parent.parent
R94=ROOT/'R94_EXTENSION'
FULL='--full' in sys.argv
commands=[]
if FULL:
 commands+=['r94_weak_projection.py','r94_two_witness_projection.py']
commands+=['r94_exact_weak_audit.py','r94_two_witness_exact_lite.py','r94_exact_handoff_budget.py']
for filename in commands:
 print('\nEXEC:',filename,flush=True)
 subprocess.run([sys.executable,str(R94/filename)],cwd=str(ROOT),check=True)
for path in [ROOT/'QLENS_R94_EXECUTED_26MODE_WEAK_DEFLECTION.npz',ROOT/'QLENS_R94_EXECUTED_TWO_WITNESS_26MODE_ARRAY.npz']:
 print('SHA256',path.name,hashlib.sha256(path.read_bytes()).hexdigest(),flush=True)
rep=json.loads((R94/'R94_TWO_WITNESS_EXACT_AUDIT.json').read_text())
assert rep['targeted_10_tests_1e_minus9_single_mode_all_pass']
assert rep['heldout_global_exceeds_13e_minus_6']
budget=json.loads((R94/'R94_EXACT_HANDOFF_BUDGET.json').read_text())
assert all(x['strict_sufficient_inequality'] for x in budget['cases'])
print('R94 ALL EXACT LOCAL CERTIFICATES PASS; CONTINUOUS CHEBYSHEV SPATIAL EVALUATION REMAINS UNEVALUATED')
