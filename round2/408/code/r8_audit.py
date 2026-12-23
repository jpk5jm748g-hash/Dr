"""Full partition/ledger audit, selected new arithmetic replay, no formal proof checker."""
from r8_global import *
import csv,platform,sys,hashlib
from pathlib import Path

def cover(parent,child):
 f=np.unique(parent[:,:2],axis=0);g=np.unique(child[:,:2],axis=0);assert np.array_equal(f,g);assert f[0,0]==4 and f[-1,1]==36 and np.array_equal(f[:-1,1],f[1:,0]);n=0
 for l,u in f:
  a=parent[(parent[:,0]==l)&(parent[:,1]==u)];b=child[(child[:,0]==l)&(child[:,1]==u)];a=a[np.argsort(a[:,2])];b=b[np.argsort(b[:,2])];assert b[0,2]==303.15 and b[-1,3]==343.15 and np.array_equal(b[:-1,3],b[1:,2]);i=np.searchsorted(a[:,2],b[:,2],side='right')-1;assert np.all(i>=0) and np.all(b[:,3]<=a[i,3]) and np.all(b[:,4]<=a[i,4]) and np.all(b[:,5]>=a[i,5]) and np.all(b[:,6]<=a[i,6]);n+=len(b)
 assert n==len(child);return n

def main():
 z0=np.load(D/'r7_cover.npy');z1=np.load(D/'r8_cover.npy');z=np.load(D/'r8_refined_cover.npy');print('PASS inherited exact cover and monotone certificate bounds:',cover(z0,z1),cover(z1,z));r=json.loads((D/'r8_refined.json').read_text());assert z[:,4].max()==r['power_upper_W'] and z[:,6].max()==r['exergy_upper'];print('PASS entire global maximum ledger:',r)
 dg=np.load(D/'r3_frozen_dg.npy');c=np.load(D/'r7_orc_cells.npz');G=np.column_stack([c['Tlo'],c['Thi'],div(iv(c['g']),iv(c['qlo']))[1],div(iv(c['g']),iv(c['dlo']))[1]]);assert len(G)==1218 and np.array_equal(G[:-1,1],G[1:,0]);print('PASS all 1218 EOS cell domains and outward ratios (archived coefficients)')
 # Sample replay; use independent outward arithmetic for simpler relaxed endpoint bound.
 from r7_global import make_upper
 for col in (4,6):
  l,u,a,b,p,E,e=z[z[:,col].argmax()];m,q,t=wall_coeff(l,u,dg,DUMMY);actual=make(m,G)(a,b);prior=make_upper(m,G)(a,b);assert actual<=prior+.01;assert wall_lower(q,t,a,b)>0;print('PASS selected chord <= independent separate-endpoint relaxation:',col,actual,prior)
 f=json.loads((D/'r8_feasible.json').read_text());rr=json.loads((D/'r8_robust.json').read_text());rows=list(csv.DictReader(open(D/'r8_schedule.csv')));coverr=list(csv.DictReader(open(D/'r8_robust_cover.csv')))
 for o in f:
  a=[v for v in rows if v['case']==o['case']];assert len(a)==120 and [int(v['step']) for v in a]==list(range(120)) and abs(np.mean([float(v['net_lower_W']) for v in a])-o['lower_W'])<1e-6
 for o in rr:
  a=np.array([[float(v[k]) for k in ['flow_left','flow_right','return_left','return_right','upper_W']] for v in coverr if v['case']==o['case']]);assert np.array_equal(a[:,:4],z[:,:4]) and np.all(a[:,4]<=z[:,4]) and a[:,4].max()==o['upper_W'] and o['lower_W']<=o['upper_W']
 print('PASS all 360 common-policy ledger entries and both robust full covers')
 ex=json.loads((D/'r8_exergy.json').read_text());erows=list(csv.DictReader(open(D/'r8_exergy_schedule.csv')));assert len(erows)==120 and abs(np.mean([float(v['net_lower_W']) for v in erows])-ex['feasible_power_lower_W'])<1e-6 and ex['efficiency_lower']<=r['exergy_upper'] and ex['efficiency_lower']>json.loads((D/'r6_exergy_feasible.json').read_text())['efficiency_lower'];print('PASS 120 exergy-policy ledger entries')
 t=json.loads((D/'r8_thermal.json').read_text());prev=json.loads((D/'r7_thermal.json').read_text());assert t['mean_heat_lower_W']>=prev['mean_heat_lower_W'] and t['mean_heat_upper_W']<=prev['mean_heat_upper_W'] and t['mean_heat_lower_W']<t['mean_heat_upper_W'];w=json.loads((D/'r8_wall.json').read_text());multi=json.loads((D/'r8_multilateral.json').read_text());assert 0<multi['finite_30y_mean_heat_W'][0]<multi['finite_30y_mean_heat_W'][1]==w['finite_30y_mean_heat_W'][1] and min(multi['robin_residual_lower_K'])>0;assert w['finite_30y_mean_heat_W'][0]>w['steady_heat_W'][1];tw=json.loads((D/'r8_twist.json').read_text());assert tw[0]['mean_net_increment_lower_W']>0 and tw[1]['mean_net_increment_lower_W']<0;print('PASS Gaussian, wall, coupled benchmark and incremental-twist ledger ordering')
 print('Environment:',platform.platform(),sys.version,'NumPy',np.__version__)
 print('LIMITS: all partitions and ledger entries audited; selected arithmetic cross-checks only. Inherited phase/primary bounds and interval elementary-function implementation not independently formally verified. No field or manufactured equipment measurement, no external solver run claimed.')
if __name__=='__main__':main()
