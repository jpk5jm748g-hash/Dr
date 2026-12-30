from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=Path(__file__).resolve().parent
j=json.loads((out/'R86_26MODE_LSQ_DIAGNOSTIC.json').read_text())
m=np.arange(14)
plt.figure(figsize=(8.3,3.5))
plt.semilogy(m,j['training_weighted_rms_per_mode_V_m'],marker='o',markersize=3,label='Weighted LS training sample')
plt.semilogy(m,j['holdout_before_per_mode_V_m'],marker='s',markersize=3,label='Original collocation: independent sample')
plt.semilogy(m,j['holdout_after_per_mode_V_m'],marker='^',markersize=3,label='LS update: independent sample')
plt.axhline(5.9e-6,linestyle='--',linewidth=1,label='26-mode error budget (not a sample criterion)')
plt.xlabel('Cylindrical Fourier order m (computed nonnegative orders)')
plt.ylabel('Diagnostic weighted sample residual [V/m]')
plt.xticks(m)
plt.grid(alpha=.2,which='both')
plt.legend(fontsize=7,ncol=2,loc='lower left')
plt.tight_layout()
plt.savefig(out/'R86_DISCRETE_RESIDUAL_DIAGNOSTICS.png',dpi=180)
plt.close()
