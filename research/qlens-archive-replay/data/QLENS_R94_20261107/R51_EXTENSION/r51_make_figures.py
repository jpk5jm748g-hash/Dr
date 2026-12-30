from pathlib import Path
import numpy as np, json
import matplotlib.pyplot as plt
out=Path(__file__).resolve().parent
r=json.loads((out/'R51_T3_FULLCURL_CERT.json').read_text())
a=json.loads((out/'R51_NUMERICAL_AUDIT.json').read_text())
fig,ax=plt.subplots(figsize=(8.4,4.4))
v=np.array(r['history'])
ax.semilogy(np.arange(1,len(v)+1),v,lw=2)
ax.scatter([len(v)],[v[-1]],s=45,zorder=3)
ax.set(xlabel='GMRES iteration',ylabel='Relative preconditioned residual',title='Auxiliary T3 vector Maxwell solver: 138-iteration residual history')
ax.grid(True,alpha=.23);fig.tight_layout();fig.savefig(out/'R51_GMRES_CONVERGENCE.png',dpi=190);plt.close(fig)
labels=['Gaussian, original','Gauss corrected','Full-vector T3 solve']
y=[a[k]['normalized_curl_rms_V_per_m'] for k in ['R50_before','R50_after','R51_full_periodic']]
fig,ax=plt.subplots(figsize=(8.4,4.2))
bars=ax.barh(labels,y)
ax.set_xscale('log');ax.set_xlim(1e-14,1)
ax.set(xlabel=r'$\mathrm{RMS}\,(\nabla\times\nabla\times E - k_0^2\epsilon_r E)/k_0^2\quad[\mathrm{V/m}]$',title='R50 to R51: same-field curl-wave residual metric')
for bb,yy in zip(bars,y):
 ax.text(yy*1.5,bb.get_y()+bb.get_height()/2,f'{yy:.3e}',va='center',fontsize=9)
ax.grid(axis='x',alpha=.18);fig.tight_layout();fig.savefig(out/'R51_CURL_RESIDUAL_COMPARISON.png',dpi=190);plt.close(fig)
