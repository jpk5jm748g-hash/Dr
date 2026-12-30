#!/usr/bin/env python3
"""Freeze binary64 cubic-cardinal coefficients used by the R86 source method."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import sys, numpy as np,hashlib,json
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'R67_EXTENSION'))
from r67_vector_26_modes import Problem
p=Problem(12,10)
f=ROOT/'R87_FROZEN_CARDINAL_DYADICS.npz'
np.savez_compressed(f, rcard_c=p.rcard.c,zcard_c=p.zcard.c,rn=p.rn,zn=p.zn,
    rcard_x=p.rcard.x,zcard_x=p.zcard.x,
    description=np.array('Frozen IEEE binary64 SciPy CubicSpline not-a-knot cardinal coefficients for R86 12x10 grid; use Fraction.from_float exactly'))
print('FROZEN',f,hashlib.sha256(f.read_bytes()).hexdigest())
