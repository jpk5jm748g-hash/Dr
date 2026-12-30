#!/usr/bin/env python3
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import json
root=Path(__file__).resolve().parent
cert=json.loads((root/'R60_EXACT_CERTIFICATE.json').read_text())
new=cert['continuous_curved_cylinder']
labels=['R58 earlier','R60 verified']
values=[21971,new['min_certified_polynomial_order_eta']]
fig,ax=plt.subplots(figsize=(7,3.2))
bars=ax.barh(labels,values,height=.55,color=['#a7b9cc','#1d658b'])
ax.invert_yaxis()
ax.set_xlabel('Chebyshev polynomial order for weighted residual < $10^{-5}$ V/m')
for bar,v in zip(bars,values):
 ax.text(bar.get_width()+250,bar.get_y()+bar.get_height()/2,f'{v:,}',va='center',fontsize=10)
ax.set_xlim(0,24500)
ax.set_title('Stronger exact outgoing-kernel bound (no continuum field execution)')
ax.grid(axis='x',alpha=.18)
fig.tight_layout()
fig.savefig(root/'R60_CHEBYSHEV_BOUND.png',dpi=180)
plt.close(fig)
