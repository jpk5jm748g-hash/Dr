#!/usr/bin/env python3
"""Regenerate ALL R102 nonoriginal numerical data; not an original R100 byte restore."""
from pathlib import Path
import sys,os,subprocess
R102=Path(__file__).resolve().parent
ROOT=R102.parent
S=R102/'scripts'; OUT=R102/'results'
env=os.environ.copy()
env.update(QLENS_R102_ROOT=str(ROOT),QLENS_R102_RESULTS=str(OUT),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
sequence=['r102_rebuild_r95_chebyshev.py','r102_exact_gram.py','r102_exact_weak_multimode.py','r102_exact_distance_gate.py','r102_exact_conditional_gates.py','r102_exact_radiative_upper.py','r102_radiation.py','r102_reduced_basis.py','r102_exact_gram_nine_source.py','r102_exact_weak_nine_source.py','r102_field_3d.py','r102_exterior_e.py']
for script in sequence:
 print('REEXECUTE',script,flush=True)
 subprocess.run([sys.executable,str(S/script)],env=env,check=True,cwd=ROOT)
print('R102 NEW DATA REEXECUTION COMPLETED; original lost R100 binary bytes remain distinct.')
