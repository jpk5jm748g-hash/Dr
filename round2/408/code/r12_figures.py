from pathlib import Path
import csv,numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1];D=R/'data';F=R/'figures';plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans'})
rows=list(csv.DictReader(open(D/'r12_network_cases.csv')));raw=np.load(D/'r12_network_history.npz');fig,ax=plt.subplots(figsize=(8,3.9))
for i,r in enumerate(rows):
 if float(r['flow_kg_s'])==18 and float(r['wave_m_s'])==1500 and float(r['dx_m'])==25:
  h=raw[f'case_{i+1:02d}'];ax.plot(h[:,0],h[:,-2]/1e6,label=r['mode'].replace('_',' ')+' '+r['close_s']+' s')
ax.axhline(.04,ls='--',lw=.9,color='black',label='vapor screen');ax.set(xlabel='Time (s)',ylabel='Minimum absolute pressure (MPa)');ax.grid(alpha=.2);ax.legend(fontsize=8,ncol=2);fig.tight_layout();fig.savefig(F/'r12_network.pdf');plt.close(fig)
rows=list(csv.DictReader(open(D/'r12_buoyancy_summary.csv')));fig,ax=plt.subplots(figsize=(7.6,3.6));
for case in sorted(set(r['case'] for r in rows)):
 rr=[r for r in rows if r['case']==case];ax.plot([float(r['beta_K_inv'])*1e4 for r in rr],[float(r['mean_buoyant_head_kPa']) for r in rr],marker='o',label=case.replace('robust_W_',''))
ax.axhline(46.456749,ls='--',color='black',lw=1,label='constant-density friction head');ax.set(xlabel='Assumed expansion coefficient (1e-4 / K)',ylabel='Mean pressure head (kPa)');ax.legend();ax.grid(alpha=.2);fig.tight_layout();fig.savefig(F/'r12_buoyancy.pdf');plt.close(fig)
