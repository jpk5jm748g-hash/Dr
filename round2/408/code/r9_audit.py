"""Full structural and dispatch ledger audit; selected numerical replay."""
from r9_global import *
from r8_audit import cover
import platform,sys

def main():
 z0=np.load(D/'r8_refined_cover.npy');z=np.load(D/'r9_cover.npy');r=json.loads((D/'r9_global.json').read_text());assert cover(z0,z)==len(z)==r['leaves'];assert z[:,4].max()==r['power_upper_W'] and z[:,6].max()==r['exergy_upper'];print('PASS complete inherited cover and both maxima',r)
 c=np.load(D/'r7_orc_cells.npz');G=np.column_stack([c['Tlo'],c['Thi'],div(iv(c['g']),iv(c['qlo']))[1],div(iv(c['g']),iv(c['dlo']))[1]]);dg=np.load(D/'r3_frozen_dg.npy');assert len(G)==1218 and np.array_equal(G[:-1,1],G[1:,0]);print('PASS EOS cover and ratio ledger')
 from r7_global import make_upper
 for col in (4,6):
  l,u,x,y,p,E,rat=z[z[:,col].argmax()];mod,q,t=coefficients(l,u,dg);ub=make(mod,G)(x,y);oldmod,oldq,oldt=wall_coeff(l,u,dg,DUMMY);assert np.max(abs(mod.A[0]-oldmod.A[0]))<1e-8 and np.max(abs(mod.A[1]-oldmod.A[1]))<1e-8;assert ub<=make_upper(oldmod,G)(x,y)+.01;assert wall_lower(q,t,x,y)>=wall_lower(oldq,oldt,x,y)-1e-8;print('PASS selected local-residual and common-chord replay',col,ub,wall_lower(q,t,x,y))
 c=np.load(D/'r9_cycles.npz');pol=json.loads((D/'r9_policy.json').read_text());rows=list(csv.DictReader(open(D/'r9_schedule.csv')));assert len(c['te'])==10 and c['denom'].shape==(10,146) and np.min(c['denom'])>0 and len(rows)==480
 for a in pol:
  case=a['case'];geo,kerr,er,terr={'nominal':(0,0,0,0),'exergy':(0,0,0,0),'tight':(.005,.001,.0001,.01),'wide':(.02,.005,.001,.05)}[case];params=[(float(lo(v*(1-geo))),float(hi(v*(1+geo)))) for v in s.MODES['combined']] if geo else None
  m,x=a['m'],a['return_K'];mod=FlowModel(m,m,'combined',dg,DUMMY,params,kerr);assert mod.valid
  row=[v for v in rows if v['case']==case];assert [int(v['step']) for v in row]==list(range(120));idx=np.array([int(np.flatnonzero(c['te']==float(v['evap_K']))[0]) for v in row]);mass=np.array([float(v['orc_kg_s']) for v in row]);ledger=np.array([float(v['net_lower_W']) for v in row]);assert mass.min()>=0
  H=add(mul(mod.A,sub(iv(348.15),iv(x))),mod.ph);th=add(iv(x),div(H,mod.C));g=sub(mul(add(iv(s.ETA_G),iv(s.FAN)),mul(tuple(c['wt'][idx].T),(lo(1-er),hi(1+er)))),mul(add(div(iv(1.),iv(s.ETA_M)),iv(s.FAN)),mul(tuple(c['wp'][idx].T),(lo(1-er),hi(1+er)))))[0];qin=mul(tuple(c['qin'][idx].T),(lo(1-er),hi(1+er)))[1];den=mul(iv(c['denom'][idx]),(lo(1-er),hi(1+er)))[1];bt=add(iv(c['bt'][idx]),(-terr,terr))[1]
  cap1=div(H,iv(qin))[0];num=mul(mod.C,sub(sub((th[0][:,None],th[1][:,None]),iv(s.DTMIN)),iv(bt)));cap2=div(num,iv(den))[0].min(axis=1);assert np.all(mass<=np.maximum(0,np.minimum(cap1,cap2)))
  idle=sub(sub(mul(iv(-s.FAN),H),mod.pw),iv(s.FIX));p=add(idle,mul(iv(mass),iv(g)))[0];assert np.max(abs(p-ledger))<1e-8 and abs(float(mean(iv(p))[0])-a['net_lower_W'])<1e-8
  if case=='exergy':
   mm,q,t=wall_coeff(m,m,dg,DUMMY);d=sub(iv(348.15),iv(x));tw=add(iv(x),mul(d,iv(np.minimum(1,np.maximum(0,t[1])))))[1];fac=sub(iv(1),div(iv(s.T0),iv(tw)))[1];eu=float(mul(mean(mul(mul(iv(q[1]),iv(fac)),d)),iv(8000.))[1]);assert eu==a['exergy_upper_W'] and float(div(iv(a['net_lower_W']),iv(eu))[0])==a['new_lower']
  print('PASS 120 exact stored dispatch entries and all 146 pinch segments',case)
 rr=json.loads((D/'r9_robust.json').read_text());rc=list(csv.DictReader(open(D/'r9_robust_cover.csv')))
 for a in rr:
  q=np.array([[float(v[k]) for k in ['flow_left','flow_right','return_left','return_right','upper_W']] for v in rc if v['case']==a['case']]);assert np.array_equal(q[:,:4],z[:,:4]) and np.all(q[:,4]<=z[:,4]) and q[:,4].max()==a['upper_W'];assert next(v['retained_lower'] for v in pol if v['case']==a['case'])<=a['upper_W'];print('PASS entire adverse cover',a['case'],len(q))
 a=json.loads((D/'r9_coupled.json').read_text());old=json.loads((D/'r8_multilateral.json').read_text());assert old['finite_30y_mean_heat_W'][0]<a['finite_30y_mean_heat_W'][0]<a['finite_30y_mean_heat_W'][1]==old['finite_30y_mean_heat_W'][1]
 tw=json.loads((D/'r9_twist.json').read_text())['near_optimal_baseline'];assert tw['lower_increment_W']>0 and tw['baseline_feasible_net_W']>6800;print('PASS coupled-domain and useful twist ledger')
 print('Environment:',platform.platform(),sys.version,'NumPy',np.__version__)
 print('LIMITS: structural audit of full covers and independent dispatch-ledger replay; selected arithmetic replays only. Inherited EOS/interval numerical assumptions not independently formally verified. No external solver or field measurement.')
if __name__=='__main__':main()
