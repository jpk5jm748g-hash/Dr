#!/usr/bin/env python3
import json, math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parent
D=json.loads((R/'R41_CERTIFICATE.json').read_text())
series=D['diagnostics']['mode_table']
xs=[v['modes'] for v in series]
ys=[v['near_with_eta_upper_diagnostic_Vperm'] for v in series]
fig,ax=plt.subplots(figsize=(7.4,4.2))
ax.plot(xs,ys,'-o',linewidth=2,markersize=6)
ax.axhline(.01,linestyle='--',label='near-field target = 0.010 V/m')
ax.set_xlabel('Retained full-vector azimuthal blocks (2M+1)')
ax.set_ylabel('Guaranteed near-field error upper bound (V/m)')
ax.set_title('R41: prescribed engineering-envelope certificate')
ax.set_xticks(xs)
ax.grid(True,alpha=.2)
ax.legend()
fig.tight_layout()
fig.savefig(R/'R41_ROBUST_MODE_BOUND.png',dpi=200)
fig.savefig(R/'R41_ROBUST_MODE_BOUND.pdf')
plt.close(fig)
fig,ax=plt.subplots(figsize=(7.4,2.8))
ax.broken_barh([(0,4)],(15,6),facecolors='tab:blue')
ax.broken_barh([(0,33.3333)],(4,6),facecolors='tab:orange')
ax.text(2,18,'G1: 4 ms',ha='center',va='center',color='white',weight='bold')
ax.text(16.66665,7,'G2: 555555 x 60 ns = 33.3333 ms',ha='center',va='center',weight='bold')
ax.set_ylim(0,23);ax.set_xlim(0,35);ax.set_xlabel('Time from frame start (ms)');ax.set_yticks([])
ax.set_title('Different temporal measurement supports')
fig.tight_layout()
fig.savefig(R/'R41_TIME_WINDOW.png',dpi=200)
fig.savefig(R/'R41_TIME_WINDOW.pdf')
plt.close(fig)
print('figures done')
