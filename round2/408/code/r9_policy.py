"""Refined feasible policies, same archived bounds and uncertainty model."""
import csv,json,sys,numpy as np
from r8_global import *
from r9_feasible_core import one
from concurrent.futures import ProcessPoolExecutor

def build(t):
 a=one(float(t),14.,331.,True);print('validated',t,len(a['bt']),flush=True);return a

def main():
 temps=[326.025,326.15,326.275,326.4,326.525,326.65,326.775,331.525,331.65,331.775]
 if (D/'r9_cycles.npz').exists() and '--rebuild' not in sys.argv:
  c=np.load(D/'r9_cycles.npz');assert np.array_equal(c['te'],temps)
 else:
  with ProcessPoolExecutor(max_workers=4) as pool: arr=list(pool.map(build,temps))
  keys=['te','qin','qout','wt','wp','denom','bt'];c={k:np.array([a[k] for a in arr]) for k in keys};np.savez(D/'r9_cycles.npz',**c)
 old=json.loads((D/'r8_feasible.json').read_text());ex=json.loads((D/'r8_exergy.json').read_text());dg=np.load(D/'r3_frozen_dg.npy');rows=[];out=[]
 for case,geo,kerr,er,terr in [('nominal',0.,0.,0.,0.),('tight',.005,.001,.0001,.01),('wide',.02,.005,.001,.05),('exergy',0.,0.,0.,0.)]:
  prior=ex if case=='exergy' else next(a for a in old if a['case']==case);best=None;params=[(float(lo(v*(1-geo))),float(hi(v*(1+geo)))) for v in s.MODES['combined']] if geo else None
  g=sub(mul(add(iv(s.ETA_G),iv(s.FAN)),mul(tuple(c['wt'].T),(lo(1-er),hi(1+er)))),mul(add(div(iv(1.),iv(s.ETA_M)),iv(s.FAN)),mul(tuple(c['wp'].T),(lo(1-er),hi(1+er)))))[0];assert g.min()>0
  qin=mul(tuple(c['qin'].T),(lo(1-er),hi(1+er)))[1];den=mul(iv(c['denom']),(lo(1-er),hi(1+er)))[1];bt=add(iv(c['bt']),(-terr,terr))[1]
  ms=prior['m']+np.array([-.25,0,.25]);xs=prior['return_K']+np.arange(-10,11)*.025
  for m in ms:
   if case=='exergy':mod,q,theta=wall_coeff(float(m),float(m),dg,DUMMY)
   else:mod=FlowModel(float(m),float(m),'combined',dg,DUMMY,params,kerr)
   assert mod.valid
   for x in xs:
    H=add(mul(mod.A,sub(iv(348.15),iv(x))),mod.ph);th=add(iv(x),div(H,mod.C));idle=sub(sub(mul(iv(-s.FAN),H),mod.pw),iv(s.FIX));cap1=div((H[0][:,None],H[1][:,None]),iv(qin))[0];num=mul(mod.C,sub(sub((th[0][:,None,None],th[1][:,None,None]),iv(s.DTMIN)),iv(bt)));cap2=div(num,iv(den))[0].min(axis=-1);flow=np.maximum(0,np.minimum(cap1,cap2));gains=mul(iv(flow),iv(g))[0];idx=gains.argmax(axis=1);ii=np.arange(len(idx));p=add(idle,iv(gains[ii,idx]))[0];P=float(mean(iv(p))[0]);value=P;eu=None
    if case=='exergy':
     d=sub(iv(348.15),iv(x));tw=add(iv(x),mul(d,iv(np.minimum(1,np.maximum(0,theta[1])))))[1];fac=sub(iv(1),div(iv(s.T0),iv(tw)))[1];eu=float(mul(mean(mul(mul(iv(q[1]),iv(fac)),d)),iv(8000.))[1]);value=float(div(iv(P),iv(eu))[0]) if P>0 else 0.
    if best is None or value>best[0]:best=(value,float(m),float(x),idx,flow[ii,idx],p,P,eu)
  value,m,x,idx,flow,p,P,eu=best;prior_val=prior['efficiency_lower'] if case=='exergy' else prior['lower_W'];r=dict(case=case,new_lower=value,retained_lower=max(value,prior_val),prior_lower=prior_val,m=m,return_K=x,net_lower_W=P,exergy_upper_W=eu,cycles=len(c['te']),pinch_segments=len(c['bt'][0]),active_cycles=len(np.unique(idx)),designs=len(ms)*len(xs));out.append(r);rows.extend([[case,i,c['te'][j],f,w] for i,(j,f,w) in enumerate(zip(idx,flow,p))]);print(r,flush=True)
 (D/'r9_policy.json').write_text(json.dumps(out,indent=2));
 with open(D/'r9_schedule.csv','w',newline='') as f:w=csv.writer(f);w.writerow(['case','step','evap_K','orc_kg_s','net_lower_W']);w.writerows(rows)
if __name__=='__main__':main()
