"""Structural audit of the complete R7 covers and selected numerical replay.
Inherited interval primitives are not a formally verified arithmetic kernel."""
from r7_global import *
from pathlib import Path
import platform,sys

def main():
 z=np.load(D/'r7_cover.npy');p=np.load(D/'r6_exergy_cover.npy');f=np.unique(z[:,:2],axis=0);assert f[0,0]==4 and f[-1,1]==36 and np.all(f[:-1,1]==f[1:,0]);pf=np.unique(p[:,:2],axis=0)
 for l,u in f:
  a=z[(z[:,0]==l)&(z[:,1]==u)];a=a[np.argsort(a[:,2])];assert a[0,2]==303.15 and a[-1,3]==343.15 and np.all(a[:-1,3]==a[1:,2]);i=np.searchsorted(pf[:,0],l,side='right')-1;pl,pu=pf[i];assert pl<=l<u<=pu;b=p[(p[:,0]==pl)&(p[:,1]==pu)];b=b[np.argsort(b[:,2])];assert np.array_equal(a[:,2:4],b[:,2:4]) and np.all(a[:,4]<=b[:,4]) and np.all(a[:,-1]<=b[:,-1])
 print('PASS full flow and return cover, exact inherited parent mapping:',len(f),len(z))
 G=np.load(D/'r7_orc_ratios.npy');c=np.load(D/'r7_orc_cells.npz');old=np.load(D/'r6_orc_cells.npz');assert np.array_equal(c['Tlo'],old['Tlo']) and np.array_equal(c['Thi'],old['Thi']) and np.all(c['g']<=old['g']) and np.all(c['qlo']>=old['qlo']) and np.all(c['dlo']>=old['dlo']);assert G[0,0]==c['Tlo'][0] and G[-1,1]==c['Thi'][-1] and np.all(G[:-1,1]==G[1:,0]);n=0
 for a,b,rq,rd in G:
  i=(c['Tlo']>=a)&(c['Thi']<=b);assert i.any();n+=i.sum();assert rq>=div(iv(c['g'][i]),iv(c['qlo'][i]))[1].max() and rd>=div(iv(c['g'][i]),iv(c['dlo'][i]))[1].max()
 assert n==len(c['Tlo']);print('PASS all EOS group ratios and inherited cell inequalities:',n,len(G))
 r=json.loads((D/'r7_global.json').read_text());assert r['power_upper_W']==max(0,z[:,4].max()) and r['exergy_upper']==z[:,-1].max();dg=np.load(D/'r3_frozen_dg.npy');
 for col in [4,6]:
  l,u,a,b,v,el,ratio=z[z[:,col].argmax()];m=FlowModel(l,u,'combined',dg,DUMMY);re=make_upper(m,G)(a,b);assert np.isfinite(re) and (re<=v+1e-6);print('PASS selected maximum-leaf upper replay:',col,v,re)
 f=json.loads((D/'r7_feasible.json').read_text());rb=json.loads((D/'r7_robust.json').read_text());rr=list(csv.DictReader(open(D/'r7_robust_cover.csv')));sched=list(csv.DictReader(open(D/'r7_schedule.csv')))
 for o in f:
  w=[float(v['net_lower_W']) for v in sched if v['case']==o['case']];assert len(w)==120 and abs(np.mean(w)-o['lower_W'])<1e-6
 for o in rb:
  a=np.array([[float(v[k]) for k in ['flow_left','flow_right','return_left','return_right','upper_W']] for v in rr if v['case']==o['case']]);assert np.array_equal(a[:,:4],z[:,:4]) and np.all(a[:,4]<=z[:,4]) and a[:,4].max()==o['upper_W'];assert o['lower_W']<=o['upper_W']
 print('PASS robust cover and all 360 schedule entries (ledger arithmetic)')
 t=json.loads((D/'r7_thermal.json').read_text());v=json.loads((D/'r6_goal.json').read_text());assert t['mean_heat_lower_W']>=v['mean_heat_lower_W'] and t['mean_heat_upper_W']<=v['mean_heat_upper_W'] and t['mean_heat_lower_W']<=t['mean_heat_upper_W'];w=json.loads((D/'r7_wall.json').read_text());assert w['steady_heat_W'][0]<w['steady_heat_W'][1] and w['steady_heat_W'][1]-w['steady_heat_W'][0]<2 and w['finite_30y_mean_heat_W'][0]>0;print('PASS thermal and actual-annulus benchmark ledger ordering')
 print('Environment:',platform.platform(),sys.version,'NumPy',np.__version__)
 print('LIMITS: full structural audit, selected numerical replay; not independent full regeneration, measured properties or field qualification.')
if __name__=='__main__':main()
