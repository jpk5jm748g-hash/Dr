import json,math
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent
j=json.loads((p/'R75_COLLISION_AUDIT.json').read_text())
r=j['self_azimuthal_results']; x=np.log([a['Nphi'] for a in r]); yre=[a['self_term_re_V_m'] for a in r];yim=[a['self_term_im_V_m'] for a in r]
s=j['predicted_logarithmic_slope_complex_V_m']
fig,ax=plt.subplots(figsize=(7.6,3.55))
ax.plot(x,yre,marker='o',label='Real self term')
ax.plot(x,yim,marker='s',label='Imaginary self term')
ax.plot(x,np.asarray(yre[0])+s[0]*(x-x[0]),ls='--',lw=1,label='Real asymptotic slope')
ax.plot(x,np.asarray(yim[0])+s[1]*(x-x[0]),ls=':',lw=1,label='Imaginary asymptotic slope')
ax.set_xlabel('log(number of azimuthal nodes)')
ax.set_ylabel('isolated coincident-node contribution (V/m)')
ax.set_title('R74 holdout: exact source/target collision causes logarithmic drift')
ax.legend(fontsize=8,ncol=2);ax.grid(alpha=.2)
fig.tight_layout();fig.savefig(p/'R75_SELF_NODE_LOG_DIVERGENCE.png',dpi=185)
