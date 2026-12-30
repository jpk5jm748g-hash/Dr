import json,math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path('/mnt/data/qlens_r42_work')
x=json.loads((root/'R42_VECTOR_DDA_BENCHMARK.json').read_text())
h=np.array([t['h_m']*1000 for t in x]);bf=np.array([complex(*t['first_born_far_forward_xyz_V'][1]) for t in x]); full=np.array([complex(*t['multi_scattered_far_forward_xyz_V'][1]) for t in x]);res=np.array([t['approx_relative_linear_residual'] for t in x])
ix=np.argsort(h)
fig,ax=plt.subplots(figsize=(8.7,4.7));ax.plot(h[ix],full.real[ix],'o-',label='Multiple scattering, Re($E_\\infty$)');ax.plot(h[ix],full.imag[ix],'s-',label='Multiple scattering, Im($E_\\infty$)')
ax.plot(h[ix],bf.real[ix],'o--',alpha=.6,label='1st Born, Re($E_\\infty$)');ax.plot(h[ix],bf.imag[ix],'s--',alpha=.6,label='1st Born, Im($E_\\infty$)')
ax.set(xlabel='Cartesian dipole spacing h (mm)',ylabel='Forward scattered complex amplitude (V)',title='R42 3-component discrete dipole multiple scattering (not continuum certified)');ax.legend(fontsize=8);ax.grid(alpha=.2);fig.tight_layout();fig.savefig(root/'R42_VECTOR_DDA_CONVERGENCE.png',dpi=190);plt.close(fig)
y=json.loads((root/'R42_29_VECTOR_DDA_DISCRETE.json').read_text())[1]
rs=y['29_discrete_vector_modal_handoffs'];mm=[k['m'] for k in rs['modal_output']];norm=[k['far_amplitude_vector_norm_V'] for k in rs['modal_output']]
fig,ax=plt.subplots(figsize=(8.7,4.2));ax.semilogy(mm,np.array(norm)+1e-22,'o-');ax.set(xlabel='Vector azimuthal source harmonic m',ylabel='|Forward-scattering amplitude| (V)',title='29 individually driven 3-component discrete dipole responses');ax.grid(alpha=.2);fig.tight_layout();fig.savefig(root/'R42_29_VECTOR_DDA_MODES.png',dpi=190);plt.close(fig)
