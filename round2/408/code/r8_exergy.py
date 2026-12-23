"""Feasible exergy-policy refinement, archived and newly validated cycle states."""
import csv,json,numpy as np
from r8_global import *
from r7_feasible import one

def main():
 old=np.load(D/'r7_feasible_cycles.npz');keys=['te','qin','qout','wt','wp','denom','bt'];new=[one(t,10.,335.,True) for t in [330.15,330.65,331.15,331.65,332.15]];arr={k:np.concatenate([old[k],np.array([a[k] for a in new])],axis=0) for k in keys};np.savez(D/'r8_exergy_cycles.npz',**arr);dg=np.load(D/'r3_frozen_dg.npy');best=None;prior=json.loads((D/'r6_exergy_feasible.json').read_text())
 gain=sub(mul(add(iv(s.ETA_G),iv(s.FAN)),tuple(arr['wt'].T)),mul(add(div(iv(1.),iv(s.ETA_M)),iv(s.FAN)),tuple(arr['wp'].T)))[0]
 for m in np.arange(8.,15.01,.25):
  mod,q,theta=wall_coeff(float(m),float(m),dg,DUMMY);assert mod.valid;tu=np.minimum(1,np.maximum(0,theta[1]));qu=q[1]
  for x in sorted(set(np.r_[np.arange(333.15,337.16,.05),335.0781005859375])):
   H=add(mul(mod.A,sub(iv(348.15),iv(x))),mod.ph);th=add(iv(x),div(H,mod.C));idle=sub(sub(mul(iv(-s.FAN),H),mod.pw),iv(s.FIX));cap1=div((H[0][:,None],H[1][:,None]),iv(arr['qin'][:,1]))[0];num=mul(mod.C,sub(sub((th[0][:,None,None],th[1][:,None,None]),iv(s.DTMIN)),iv(arr['bt'])));cap2=div(num,iv(arr['denom']))[0].min(axis=-1);flow=np.maximum(0,np.minimum(cap1,cap2));g=mul(iv(flow),iv(gain))[0];idx=g.argmax(axis=1);ii=np.arange(len(idx));p=add(idle,iv(g[ii,idx]))[0];P=float(mean(iv(p))[0]);d=sub(iv(348.15),iv(x));tw=add(iv(x),mul(d,iv(tu)))[1];fac=sub(iv(1),div(iv(s.T0),iv(tw)))[1];eu=float(mul(mean(mul(mul(iv(qu),iv(fac)),d)),iv(8000.))[1]);val=float(div(iv(P),iv(eu))[0]) if P>0 else 0.
   if best is None or val>best[0]:best=(val,float(m),float(x),P,eu,idx,flow[ii,idx],p)
 val,m,x,P,eu,idx,flow,p=best;assert val>=prior['efficiency_lower'];res=dict(efficiency_lower=val,m=m,return_K=x,feasible_power_lower_W=P,wall_exergy_upper_W=eu,cycles=len(arr['te']),new_cycles=5,active_cycles=len(np.unique(idx)));(D/'r8_exergy.json').write_text(json.dumps(res,indent=2));print(res,flush=True)
 with open(D/'r8_exergy_schedule.csv','w',newline='') as f:w=csv.writer(f);w.writerow(['step','evap_K','orc_kg_s','net_lower_W']);w.writerows([[i,arr['te'][j],v,h] for i,(j,v,h) in enumerate(zip(idx,flow,p))])
if __name__=='__main__':main()
