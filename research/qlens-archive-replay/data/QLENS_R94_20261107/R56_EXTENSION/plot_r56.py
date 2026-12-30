from pathlib import Path
import json,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parent
r=json.loads((R/'R56_GMRES_CORRECTION_CERT.json').read_text())
keys=['R52_reference_rel_residual','R55_scaled_rel_residual','R56_maxwell_GMRES_corrected_rel_residual']
vals=[r[k] for k in keys]
fig,ax=plt.subplots(figsize=(8.5,3.4))
ax.barh(['R52 original outgoing collocation','R55 scalar power adjustment','R56 Maxwell GMRES correction'],vals)
ax.set_xscale('log')
ax.set_xlim(1e-16,1)
ax.set_xlabel('Relative finite-dimensional Maxwell equation residual (log scale)')
ax.invert_yaxis()
for y,v in enumerate(vals): ax.text(v*1.18,y,f'{v:.3e}',va='center',fontsize=9)
ax.grid(axis='x',alpha=.25)
fig.tight_layout()
fig.savefig(R/'R56_DIRECT_MAXWELL_CORRECTION.png',dpi=180)
