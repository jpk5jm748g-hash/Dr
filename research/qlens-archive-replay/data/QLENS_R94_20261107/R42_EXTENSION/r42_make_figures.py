import json,math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path('/mnt/data/qlens_r42_work')
x=json.loads((p/'R42_CERTIFICATION_LEDGER.json').read_text())
b=x['modal_residual_gluing'];n=29;eta=b['prior_global_normalized_residual_threshold_V_per_m']
kn=905.8970433343809;tail=8.90481e-7
vals=[kn*(tail+eta*math.sqrt(k)) for k in range(1,30)]
fig,ax=plt.subplots(figsize=(8.1,4.3));ax.plot(range(1,30),vals,marker='.',label='Uniform per-mode eta = 1e-5 V/m')
ax.axhline(.01,color='0.3',linestyle='--',label='Near-field error target 0.01 V/m')
ax.plot([29],[kn*(tail+eta)],marker='s',markersize=9,label='Correct aggregated eta = 1e-5 V/m')
ax.set(xlabel='Number of independent azimuthal residual blocks',ylabel='Certified near-field error envelope (V/m)',title='Global vs per-mode residual certification')
ax.grid(alpha=.25);ax.legend(fontsize=9);fig.tight_layout();fig.savefig(p/'R42_MODAL_ERROR_BUDGET.png',dpi=180);plt.close(fig)
