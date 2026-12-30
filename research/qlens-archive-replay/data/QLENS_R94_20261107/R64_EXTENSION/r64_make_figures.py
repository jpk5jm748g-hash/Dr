#!/usr/bin/env python3
"""Reproducible R64 descriptive figures. Numeric curves are not proofs."""
from pathlib import Path
from fractions import Fraction as F
from math import factorial,sqrt
import json,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
b=F(1887,800)
def t(n):return b**(2*n)/factorial(n)**2
def new_tail2(m):return 2*t(m)/(m+2)+2*t(m+1)/(m+3)+4*t(m+2)/((m+4)*(1-b*b/(m+3)**2))
def old_tail2(m):return 18*t(m)/(1-(b/(m+1))**2)
ms=np.arange(9,19)
fig,ax=plt.subplots(figsize=(8.5,4.6))
ax.semilogy(ms,[sqrt(float(old_tail2(int(m)))) for m in ms],'o--',label='R63 bound: 3 x factorial majorant')
ax.semilogy(ms,[sqrt(float(new_tail2(int(m)))) for m in ms],'o-',label='R64 bound: Bessel inequality + physical radial weight')
ax.axhline(1e-5,ls=':',label='Target 1e-5 V/m')
ax.axhline(1.88e-7,ls=':',label='R63 33-mode target 1.88e-7 V/m')
ax.axvline(13,ls='--',alpha=.6)
ax.axvline(15,ls='--',alpha=.6)
ax.set(xlabel='Angular cutoff M (2M+1 vector modes)',ylabel='Certified normalized incident-source upper bound (V/m)',
       title='R64: improved EXACT angular truncation on original graded cylinder')
ax.legend(fontsize=7);ax.grid(True,alpha=.17);fig.tight_layout();fig.savefig(ROOT/'R64_WEIGHTED_ANGULAR_BOUNDS.png',dpi=160);plt.close(fig)
cert=json.loads((ROOT/'R64_TE0_HIGH_ORDER_CERT.json').read_text())
arr=cert['results']
fig,ax=plt.subplots(figsize=(8,4.1))
labels=[f"{x['nr']}x{x['nz']}" for x in arr]
ax.semilogy(labels,[x['independent_quadrature_residual_relative'] for x in arr],marker='o',label='Independent re-quadrature relative residual')
ax.semilogy(labels,[x['off_center_sampled_m0_weighted_residual_diagnostic_V_m'] for x in arr],marker='s',label='Off-center one-point/cell weighted residual (V/m)')
ax.set(xlabel='Curved-cylinder r x z cells',ylabel='Value (log scale)',
       title='Executed m=0 toroidal Maxwell collocation: mesh residual is not continuum certification')
ax.grid(True,alpha=.2);ax.legend(fontsize=7);fig.tight_layout();fig.savefig(ROOT/'R64_TE0_RESIDUAL_COMPARISON.png',dpi=160);plt.close(fig)
with np.load(ROOT/'R64_TE0_HIGH_ORDER_SOLUTION.npz') as z:
    p=z['p_phi0'].reshape(10,8)
fig,ax=plt.subplots(figsize=(7.5,4.2))
im=ax.imshow(abs(p).T,origin='lower',extent=[0,25,-5,5],aspect='auto',interpolation='nearest')
ax.set(xlabel='Radius r (mm)',ylabel='Height z (mm)',title='Executed m=0 toroidal mode: piecewise-constant |P_phi| (diagnostic)')
fig.colorbar(im,ax=ax,label='Polarization magnitude (V/m)')
fig.tight_layout();fig.savefig(ROOT/'R64_TE0_SOLUTION_MAP.png',dpi=160);plt.close(fig)
print('Created 3 R64 figures')
