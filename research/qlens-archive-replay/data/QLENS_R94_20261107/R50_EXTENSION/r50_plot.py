import json,numpy as np,matplotlib.pyplot as plt
from pathlib import Path
p=Path(__file__).resolve().parent
x=json.loads((p/'R50_GAUSS_PROJECTION_CERT.json').read_text())
its=x['iterations'];steps=np.array([r['iteration']-1 for r in its]+[28]);res=np.array([r['relative_displacement_divergence_residual'] for r in its]+[x['final_relative_Hminus1_Gauss_residual']]);rate=x['physical_chi_max']
fig,ax=plt.subplots(figsize=(7.5,4.4),dpi=160)
ax.semilogy(steps,res,'o-',markersize=3.2,label='Measured periodic-grid Gauss defect')
ax.semilogy(steps,rate**steps,'--',label='Proved $L^2$ contraction bound')
ax.axhline(1e-5,ls=':',label='Relative defect $10^{-5}$')
ax.set(xlabel='Completed correction steps',ylabel='Normalized divergence defect',title='R50: Constructive dielectric Gauss correction from R46 data')
ax.set_xlim(0,28);ax.set_ylim(1e-13,2)
ax.legend(fontsize=8);ax.grid(True,alpha=.25)
fig.tight_layout();fig.savefig(p/'R50_GAUSS_CONTRACTION.png');plt.close(fig)
