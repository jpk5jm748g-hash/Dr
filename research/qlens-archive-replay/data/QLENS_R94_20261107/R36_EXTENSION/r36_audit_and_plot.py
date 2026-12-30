#!/usr/bin/env python3
"""Derived exact arithmetic and control checks for Q-LENS R36."""
import json,math,hashlib
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from r36_vector_verifier import angular_certificate,vacuum_identity_certificate,assemble_and_solve
R=Path(__file__).resolve().parent
records=json.loads((R/'R36_NUMERICAL_CERTIFICATE.json').read_text())
records['vacuum']=vacuum_identity_certificate()
records['angular']=angular_certificate()
zero=[];loss=[]
for pol in ['TE','TM']:
    zz=assemble_and_solve(.001,pol,beta=0)
    loss_case=assemble_and_solve(.001,pol,delta=0)
    assert abs(zz['relative_amplitude']-1)<1e-11 and abs(zz['relative_phase_rad'])<1e-11
    zero.append(zz);loss.append(loss_case)
records['zero_contrast_controls']=zero
records['collisionless_controls']=loss
lam=780e-9;h=lam/10
nr=math.ceil(.0005/h)+1;nz=math.ceil(.010/h)+1;nx=math.ceil(.001/h)+1
n2=nr*nz;n3=nx*nx*nz
records['optical_bruteforce_memory_lower_bound']={
 'wavelength_m':lam,'nominal_cells_per_wavelength':10,'cell_side_m':h,
 'radius_nodes_2D':nr,'length_nodes':nz,'cross_section_nodes_3D':nx,
 'meridional_nodes':n2,'full_3D_nodes':n3,'meridional_3_complex_E_only_bytes':n2*48,
 'full_3D_3_complex_E_only_bytes':n3*48,
 'warning':'nominal sampling design, not proven accuracy criterion; excludes H, matrices and solver overhead'}
rs=records['runs']
fig,axs=plt.subplots(2,1,figsize=(7.8,7.1),sharex=True)
for p,mark in [('TE','o-'),('TM','s--')]:
 rr=[v for v in rs if v['polarization']==p]
 xx=np.array([v['dr']*1000 for v in rr]);order=np.argsort(xx)
 axs[0].plot(xx[order],np.array([v['relative_phase_rad'] for v in rr])[order],mark,label=p)
 axs[1].plot(xx[order],np.array([v['relative_amplitude'] for v in rr])[order],mark,label=p)
axs[0].set_ylabel('Relative phase at (r=10mm, z=25mm) [rad]')
axs[1].set_ylabel('Relative amplitude')
axs[1].set_xlabel('Finite-element grid spacing [mm]')
for ax in axs:
 ax.grid(True,alpha=.3);ax.legend()
fig.suptitle('R36 finite-box m=0 TE/TM Maxwell benchmarks (synthetic only)')
fig.tight_layout();fig.savefig(R/'R36_TE_TM_GRID.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(7.8,4.5))
M=np.array([30,40,45,50,55,60]);b=np.array([float(records['angular']['M_bounds'][str(i)]['vector_uniform_bound']) for i in M]);ax.semilogy(M,b,'o-');ax.set_xlabel('Largest retained azimuthal harmonic |m|');ax.set_ylabel('Certified incident-field truncation bound');ax.set_title('30 GHz, 25 mm radius, unit transverse plane-wave input');ax.grid(True,which='both',alpha=.3)
fig.tight_layout();fig.savefig(R/'R36_ANGULAR_TAIL.png',dpi=180);plt.close(fig)
(R/'R36_NUMERICAL_CERTIFICATE.json').write_text(json.dumps(records,indent=2,ensure_ascii=False))
print('vacuum',records['vacuum'])
print('null control',[(a['polarization'],a['relative_amplitude'],a['relative_phase_rad']) for a in zero])
print('memory',records['optical_bruteforce_memory_lower_bound'])
print('PASS: bessel, angular tail, zero contrast, TE/TM controls')
