from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sys
sys.path.insert(0,str(Path(__file__).parent))
import r52_outgoing_collocation as B
OUT=Path(__file__).parent
popen=np.load(OUT/'R52_OPEN_COLLOCATION_Q20.npz')['polarization']
pp=B.NPper
angles=np.linspace(0,90,181)
ff=np.array([B.farfield([np.sin(np.deg2rad(a)),0,np.cos(np.deg2rad(a))],popen)[1] for a in angles])
fp=np.array([B.farfield([np.sin(np.deg2rad(a)),0,np.cos(np.deg2rad(a))],pp)[1] for a in angles])
fig,ax=plt.subplots(figsize=(7.2,4.0))
ax.plot(angles,abs(ff),label='Self-consistent outgoing cell solve')
ax.plot(angles,abs(fp),label='R51 periodic-source radiation',ls='--')
ax.set(xlabel='Observation polar angle (degrees)',ylabel='|Far-field y amplitude| (V)',title='Q-LENS R52: open-boundary radiation, 30 GHz')
ax.axvline(np.rad2deg(np.arcsin(.3)),lw=.8,ls=':',label='Incident direction')
ax.grid(True,alpha=.22);ax.legend(fontsize=8);fig.tight_layout()
fig.savefig(OUT/'R52_OUTGOING_ANGULAR_FARFIELD.png',dpi=170)
plt.close(fig)
vals=json.load(open(OUT/'R52_CROSS_CHECK.json'))['cross_quadrature']
fig,ax=plt.subplots(figsize=(7.2,3.8))
ax.semilogy([v['stored_quadrature_order'] for v in vals], [v['relative_outgoing_equation_residual'] for v in vals],marker='o')
ax.set(xlabel='Source-cube Gauss quadrature order',ylabel='Relative residual evaluated with order 20',title='Q-LENS R52: quadrature consistency, same 2.5 mm grid')
ax.grid(True,alpha=.25);fig.tight_layout()
fig.savefig(OUT/'R52_QUADRATURE_CROSSCHECK.png',dpi=170)
plt.close(fig)
