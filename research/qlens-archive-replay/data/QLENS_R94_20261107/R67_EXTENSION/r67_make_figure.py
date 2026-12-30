from pathlib import Path
import json,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
m=json.load(open(ROOT/'R67_NUMERICAL_RESULT.json'))
r=json.load(open(ROOT/'R67_LEAST_SQUARES_CERTIFICATE.json'))
x=np.arange(14)
y0=np.array(m['off_grid']['per_mode_eta_diagnostic'])
y1=np.array([z['optimized_sample_l2'] for z in r['per_mode']])
fig,ax=plt.subplots(figsize=(8,4.1))
ax.semilogy(x,y0,'o-',label='Original collocation: 2x2 Gauss sample')
ax.semilogy(x,y1,'s-',label='Least-squares: fit-point sample')
ax.axhline(1e-5,linestyle='--',color='.35',label='Target (per-mode reference only)')
ax.set_xlabel('Fourier mode m, nonnegative branch')
ax.set_ylabel('Discrete weighted residual (V/m)')
ax.set_xticks(x);ax.grid(True,alpha=.22)
ax.legend(fontsize=8);fig.tight_layout()
fig.savefig(ROOT/'R67_26_MODES_NUMERICAL_DIAGNOSTICS.png',dpi=190)
plt.close(fig)
