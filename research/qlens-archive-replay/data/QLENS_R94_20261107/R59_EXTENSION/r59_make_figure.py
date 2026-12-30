import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path
src=Path(__file__).resolve().parent
v=[1e-5,2.6699e-3,2.66982e-3]
labels=['Acceptance target','R52 rigorous lower','R58 transferred lower']
fig,ax=plt.subplots(figsize=(8.2,2.7))
ax.barh(labels,v, color=['#8297a1','#1b607b','#447d87'],height=.54)
ax.set_xscale('log'); ax.set_xlim(3e-6, 9e-3)
ax.set_xlabel('Loss-weighted constitutive residual (V/m), log scale')
ax.set_title('Q-LENS R59 | Actual executed R58 voxel field, not continuum-certified')
for k,val in enumerate(v):
 ax.text(val*1.1,k, f'{val:.7g}',va='center',fontsize=9)
ax.invert_yaxis();ax.grid(axis='x',alpha=.20);fig.tight_layout(); fig.savefig(src/'R59_CERTIFIED_LOWER_BOUNDS.png',dpi=180);plt.close(fig)
