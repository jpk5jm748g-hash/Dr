import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
W=Path(__file__).resolve().parent
labels=['Spline\n10×8\nq3/96','Spectral\n10×8\nq4/128','Spectral\n10×8\nq6/256','Spectral\n14×10\nq4/128','Spectral\n14×10\nq6/256']
fit=[.0011722909452312425,8.308865266396586e-05,8.250714760042465e-05,3.902970315348718e-06,1.9566648373311345e-06]
hold=[.0018868682097654872,.001988444336992788,.0016683987888781737,.0006886491108660192,.00021697500641922204]
fig,ax=plt.subplots(figsize=(10,4.4))
x=range(len(labels))
ax.plot(x,fit,marker='o',label='Fit-point weighted residual (quadrature diagnostic)')
ax.plot(x,hold,marker='s',label='Independent-point weighted residual (quadrature diagnostic)')
ax.axhline(1.3e-5,color='gray',ls='--',linewidth=1.4,label='Proposed threshold: 1.3 × 10^-5 V/m')
ax.set_yscale('log')
ax.set_xticks(list(x),labels)
ax.set_ylabel('Residual diagnostic (V/m), log scale')
ax.set_title('Q-LENS R74 — TE $m=0$ refinement: fitting versus independent checks')
ax.grid(axis='y',alpha=.25)
ax.legend(loc='upper right',fontsize=7.5)
fig.tight_layout()
fig.savefig(W/'R74_TE0_FIT_HOLDOUT.png',dpi=185)
plt.close(fig)
