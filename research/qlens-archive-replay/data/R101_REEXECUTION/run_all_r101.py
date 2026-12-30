#!/usr/bin/env python3
"""Re-execute R101's actual numerical+exact computations (updates generated files).
Requires Python 3.11+ and numpy/scipy. Installed R94 original path is a sibling.
Run frozen SHA audit BEFORE running this script; regenerated JSON runtimes differ.
"""
from pathlib import Path
import os,subprocess,sys
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
steps=[ROOT/'REBUILT_NONORIGINAL/rebuild_weak_26mode_from_r94.py',
       HERE/'r101_cheb_numeric.py',HERE/'r101_reduced_basis.py',
       HERE/'r101_exact_gram.py',HERE/'r101_exact_weak.py',
       HERE/'r101_radiation.py',HERE/'r101_field_3d.py',
       HERE/'r101_exterior_e.py',HERE/'r101_make_figure.py']
env=os.environ.copy();env['OPENBLAS_NUM_THREADS']='1';env['OMP_NUM_THREADS']='1';env['PYTHONDONTWRITEBYTECODE']='1'
for i,script in enumerate(steps,1):
    print(f'[{i}/{len(steps)}] RUN {script.relative_to(ROOT)}',flush=True)
    subprocess.run([sys.executable,str(script)],cwd=str(script.parent),env=env,check=True)
print('REEXECUTION FINISHED. Numeric outputs are not the missing original R100 files and no Maxwell upper is certified.')
