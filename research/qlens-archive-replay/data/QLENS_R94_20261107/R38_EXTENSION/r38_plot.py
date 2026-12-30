from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
j=json.loads((P/'R38_CERTIFICATE.json').read_text())['certified_symbolic_constants']
f=float(j['farfield_m_per_residual']);e=float(j['nearfield_E_per_residual_at_d_0p01m'])
x=np.logspace(-10,-2,250)
fig,ax=plt.subplots(figsize=(8.3,4.7));ax.loglog(x,f*x,label='Far-field amplitude error (V)');ax.loglog(x,e*x,label='Near-field E error at d = 1 cm (V/m)');
ax.axvline(float(j['sufficient_uniform_volume_residual_for_nearfield_err_1e-2_Vperm_at_d_1cm']),linestyle=':',color='0.45');
ax.set_xlabel(r'Verified continuous VIE residual bound $\|\rho\|_{\infty}$ (V/m)')
ax.set_ylabel('Certified upper bound (different units as marked)')
ax.set_title('R38: exact passive-cylinder residual-to-observable certificate')
ax.grid(True,which='both',alpha=.25);ax.legend(loc='upper left')
fig.tight_layout();fig.savefig(P/'R38_RESIDUAL_CERTIFICATE.png',dpi=185);fig.savefig(P/'R38_RESIDUAL_CERTIFICATE.pdf');plt.close(fig)
