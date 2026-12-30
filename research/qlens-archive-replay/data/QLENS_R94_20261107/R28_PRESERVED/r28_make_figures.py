#!/usr/bin/env python3
from pathlib import Path
import json, math
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
out=Path(__file__).parent/'figures'; out.mkdir(exist_ok=True)
cert=json.loads((Path(__file__).parent/'data'/'R28_NUMERICAL_CERTIFICATE.json').read_text())

fig,ax=plt.subplots(figsize=(14,7.7))
ax.set_xlim(0,14);ax.set_ylim(0,8);ax.axis('off')
def panel(x,y,w,h,title,sub,fc='#f7f9fc'):
 p=FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.13,rounding_size=0.13',linewidth=1.2,edgecolor='#335477',facecolor=fc)
 ax.add_patch(p)
 ax.text(x+w/2,y+h-.4,title,ha='center',va='center',fontsize=12,fontweight='bold')
 ax.text(x+w/2,y+h-1.0,sub,ha='center',va='center',fontsize=9)
def arr(x1,y1,x2,y2,lab=None):
 a=FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=18,linewidth=1.7,color='#365e82')
 ax.add_patch(a)
 if lab: ax.text((x1+x2)/2,(y1+y2)/2+.2,lab,ha='center',fontsize=9)
panel(.3,3.15,2.2,2.45,'FOUR OPTICAL MODES','a1, a2, a3, a4', '#eaf3ff')
for i in range(4):
 ax.text(1.4,4.15-(i-.5)*.26,f'Mode {i+1}',ha='center',fontsize=9)
panel(3.1,2.55,3.3,3.65,'PASSIVE 28-PORT MESH','C* C = I4, 28 x 4 isometry','#effcf7')
ax.text(4.75,4.45,'4 singles + 6 pairs x 4 phases',ha='center',fontsize=10)
ax.text(4.75,4.0,'No sequential phase switching',ha='center',fontsize=10)
ax.text(4.75,3.55,'Unitarily extended to 28 ports',ha='center',fontsize=9)
panel(7.15,3.15,2.55,2.4,'28 OUTPUT SPOTS','16 pixels per spot', '#fff8e9')
ax.text(8.425,4.15,'448 calibrated camera pixels',ha='center',fontsize=9)
panel(10.55,3.1,3.05,2.55,'G(1) RECONSTRUCTION','Hermitian 4 x 4 matrix', '#f5efff')
ax.text(12.1,4.1,'rank(A) = 16',ha='center',fontsize=10)
ax.text(12.1,3.72,'sigma_min(A) = 1/7',ha='center',fontsize=10)
arr(2.52,4.4,3,4.4);arr(6.48,4.4,7.04,4.4);arr(9.76,4.4,10.48,4.4)
ax.text(7,7.5,'Q-LENS R28 | SIMULTANEOUS FOUR-MODE GLAUBER COHERENCE ANALYZER',ha='center',fontsize=17,fontweight='bold')
ax.text(7,6.9,'Constructive design diagram - not an as-built apparatus or a photograph',ha='center',fontsize=10,style='italic')
ax.text(7,1.45,'C rows: e_i / sqrt(7), and [e_i + exp(i phase) e_j] / sqrt(14) for each pair',ha='center',fontsize=12)
ax.text(7,.85,'Tolerance: ||delta C_k||_2 <= 0.005  =>  sigma_min(A_actual) >= 0.1227249',ha='center',fontsize=12)
fig.savefig(out/'R28_28PORT_ARCHITECTURE_EN.pdf',bbox_inches='tight')
fig.savefig(out/'R28_28PORT_ARCHITECTURE_EN.png',dpi=170,bbox_inches='tight'); plt.close(fig)

fig,ax=plt.subplots(figsize=(13.5,5.2))
ax.set_xlim(0,360);ax.set_ylim(-.4,4);ax.set_yticks([])
for k in range(6):
 xx=k*60
 ax.add_patch(Rectangle((xx,1),10,1.25,linewidth=1,edgecolor='#275e93',facecolor='#cce5fa'))
 ax.add_patch(Rectangle((xx+10,1),50,1.25,linewidth=.7,edgecolor='#aaaaaa',facecolor='#eeeeee'))
 ax.text(xx+5,1.62,'10 ns',rotation=90,va='center',ha='center',fontsize=8)
 ax.text(xx+35,1.62,'50 ns recovery',va='center',ha='center',fontsize=8)
ax.set_xticks(np.arange(0,361,60));ax.set_xlabel('Time (ns)')
ax.text(180,3.35,'Q-LENS R28 | RESET-GATED PHOTON-CORRELATION CHANNEL',ha='center',fontsize=16,fontweight='bold')
ax.text(180,2.77,'Every 60 ns: 10 ns active + 50 ns reset/guard interval',ha='center',fontsize=11)
ax.text(180,.25,'Independent preparations and calibrated detector reset are required for the binomial confidence interval.',ha='center',fontsize=9)
fig.savefig(out/'R28_GATED_CORRELATION_EN.pdf',bbox_inches='tight')
fig.savefig(out/'R28_GATED_CORRELATION_EN.png',dpi=170,bbox_inches='tight');plt.close(fig)

fig,ax=plt.subplots(figsize=(10.5,5.3))
ss=cert['C04_parallel']['singular_values']
ax.bar(np.arange(1,17),ss)
ax.axhline(1/7,linewidth=1,linestyle='--',label='Exact minimum 1/7')
ax.axhline(cert['C04_parallel']['min_singular_for_all_accepted_transfers'],linestyle=':',linewidth=1,label='Full tolerance-set floor')
ax.set_xticks([1,4,8,12,16]);ax.set_ylabel('Singular value');ax.set_xlabel('Hermitian parameter index (sorted)')
ax.set_title('R28 | 28-output intensity map singular spectrum');ax.legend()
fig.savefig(out/'R28_RECONDITIONING_EN.pdf',bbox_inches='tight')
fig.savefig(out/'R28_RECONDITIONING_EN.png',dpi=170,bbox_inches='tight');plt.close(fig)
print('Figure files created:',*[p.name for p in out.iterdir()])
