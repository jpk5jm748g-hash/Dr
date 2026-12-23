"""Reproduce final design and evaluate zero-load recovery in its line-source model."""
import json,numpy as np
from scipy.special import exp1
from r10_plant import *
S=json.loads((DATA/'r10_summary.json').read_text())['grid_best_refined'];a,h=run('recovery_replay',steps=S['steps'],ax=S['axial'],m=S['m_kg_s'],ret=S['return_C']+273.15,cap_W=S['cap_W'],save_loads=True);assert abs(a['net_kW']-S['net_kW'])<1e-12
z=np.load(DATA/'r10_final_loads.npz');q=z['q'];dt=float(z['dt']);k=float(z['k']);cv=float(z['cv']);dist=np.abs(np.arange(N)[:,None]-np.arange(N)[None,:])*B['spacing_m'];dist=dist.astype(float);np.fill_diagonal(dist,B['bore_radius_m']);n=len(q)
def G(t):
 out=np.zeros((len(t),N,N));ok=t>0;out[ok]=exp1(dist[None]**2/(4*k/cv*t[ok,None,None]))/(4*np.pi*k);return out
res=[]
for y in [0,1,5,10,30,100]:
 t=(n-np.arange(n))*dt+y*YEAR;K=G(t)-G(t-dt);deficit=np.einsum('ijk,ilk->lj',K,q);assert deficit.min()>=0;res.append(dict(shutdown_year=y,mean_wall_deficit_K=float(deficit.mean()),max_wall_deficit_K=float(deficit.max())))
assert all(res[i]['mean_wall_deficit_K']>res[i+1]['mean_wall_deficit_K'] for i in range(len(res)-1));writecsv('r10_recovery.csv',res);print('PASS final operation replay and recovery monotonicity',res)
