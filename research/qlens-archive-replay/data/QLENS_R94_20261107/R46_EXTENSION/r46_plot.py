import json, pathlib
import matplotlib.pyplot as plt
R=pathlib.Path(__file__).resolve().parent
D=json.loads((R/'R46_FIRST_BORN_HANDOFF_CERTIFICATE.json').read_text())
grid=D['grid']
h=[r['h_mm'] for r in grid]
bias=[r['exact_forward_first_born_bias_abs_V'] for r in grid]
limit=[r['rigorous_sufficient_bias_upper_V'] for r in grid]
plt.figure(figsize=(7.5,4.5))
plt.plot(h,bias,'o-',label='Exact first-Born bias')
plt.plot(h,limit,'s--',label='Proved sufficient upper bound')
plt.axhline(1e-3,ls=':',label='1 mV design target')
plt.xlabel('Uniform voxel spacing h (mm)');plt.ylabel('Born coefficient discrepancy (V)')
plt.title('Q-LENS R46: finite-voxel forward-field handoff')
plt.yscale('log');plt.grid(alpha=.22);plt.legend()
plt.tight_layout();plt.savefig(R/'R46_FIRST_BORN_BIAS.png',dpi=170);plt.close()
# Modest differences don't give error bounds; plot as diagnostics only
hf=[f"{grid[i]['h_mm']} to {grid[i+1]['h_mm']}" for i in range(len(grid)-1)]
raw=[grid[i]['intergrid_original_difference_V'] for i in range(len(grid)-1)]
cor=[grid[i]['intergrid_born_corrected_difference_V'] for i in range(len(grid)-1)]
import numpy as np
x=np.arange(len(hf));w=.32
plt.figure(figsize=(7.5,4.2))
plt.bar(x-w/2,raw,w,label='Original R44 outputs')
plt.bar(x+w/2,cor,w,label='First-Born-consistency corrected')
plt.xticks(x,hf);plt.ylabel('Adjacent-grid far-field difference (V)')
plt.xlabel('Successive voxel spacings (mm)')
plt.title('Diagnostic only: intergrid changes are not truth-error bars')
plt.grid(axis='y',alpha=.2);plt.legend();plt.tight_layout()
plt.savefig(R/'R46_INTERGRID_DIAGNOSTIC.png',dpi=170);plt.close()
