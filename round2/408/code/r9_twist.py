"""Matched-control incremental twist benefit using active-pinch exclusion.
The feasible heat exchanger has continuous enthalpy-temperature constraints;
archived 146 segments exclude constraints that cannot attain the minimum.
No measured or CFD transfer coefficient is asserted."""
import json,numpy as np
from r8_global import *

def main():
 dg=np.load(D/'r3_frozen_dg.npy');c=np.load(D/'r9_cycles.npz');o=np.load(D/'r7_orc_cells.npz');out=[];best=None;bestnear=None
 # Examine fixed evaporation schedules (same cycle in both geometries), including
 # the colder return regime where the boiling pinch may dominate.
 for m in [10.,12.,14.,14.456775141656504,15.,16.,18.]:
  a=FlowModel(m,m,'conductive',dg,DUMMY);b=FlowModel(m,m,'combined',dg,DUMMY);assert a.valid and b.valid;dpw=sub(b.pw,a.pw)
  for x in np.arange(325.15,334.151,.25):
   H=lambda model:add(mul(model.A,sub(iv(348.15),iv(x))),model.ph);H0,H1=H(a),H(b);dh=sub(H1,H0);assert dh[0].min()>0
   th0=add(iv(x),div(H0,a.C));th1=add(iv(x),div(H1,b.C));idle0=sub(sub(mul(iv(-s.FAN),H0),a.pw),iv(s.FIX));idle1=sub(sub(mul(iv(-s.FAN),H1),b.pw),iv(s.FIX))
   for j,te in enumerate(c['te']):
    k=int(np.searchsorted(o['Thi'],te));assert o['Tlo'][k]<=te<=o['Thi'][k]
    bt=c['bt'][j];den=c['denom'][j];qin=tuple(c['qin'][j]);g=sub(mul(add(iv(s.ETA_G),iv(s.FAN)),tuple(c['wt'][j])),mul(add(div(iv(1.),iv(s.ETA_M)),iv(s.FAN)),tuple(c['wp'][j])));assert g[0]>0
    n0=mul(a.C,sub(sub((th0[0][:,None],th0[1][:,None]),iv(s.DTMIN)),iv(bt)));cap0=div(n0,iv(den))[0];hcap0=div(H0,iv(qin[1]))[0]
    if cap0.min()<=0:continue
    # At H1, true bubble cap <= using certified lower latent+superheat enthalpy.
    bub=div(mul(b.C,sub(sub(th1,iv(s.DTMIN)),iv(te))),iv(o['dlo'][k]))[1]
    eligible=cap0<=bub[:,None];cold=hcap0<=bub
    # A constraint excluded at H0 remains excluded everywhere along H0..H1.
    Dmax=np.max(np.where(eligible,den[None,:],0.),axis=1);Dmax=np.maximum(Dmax,np.where(cold,qin[1],0.));assert Dmax.min()>0
    slope=sub(div(iv(g[0]),iv(Dmax)),iv(s.FAN));gain=sub(mul(iv(slope[0]),iv(dh[0])),dpw)[0];lb=float(mean(iv(gain))[0]);
    flow0=np.minimum(hcap0,cap0.min(axis=1));net0=float(mean(add(idle0,mul(iv(flow0),iv(g[0]))))[0]);
    rec=dict(m=m,return_K=float(x),evap_K=float(te),lower_increment_W=lb,baseline_feasible_net_W=net0,mean_extra_available_heat_W=float(mean(iv(dh[0]))[0]),pump_extra_upper_W=float(dpw[1]),mean_max_active_denominator_Jkg=float(Dmax.mean()),cold_end_excluded_steps=int((~cold).sum()),min_slope=float(slope[0].min()))
    if best is None or lb>best['lower_increment_W']:best=rec
    if net0>6800 and (bestnear is None or lb>bestnear['lower_increment_W']):bestnear=rec
    out.append(rec)
 res=dict(scope='fixed common cycle and primary controls, frozen model and assumed correlation coefficients only',evaluated=len(out),best=best,near_optimal_baseline=bestnear);(D/'r9_twist.json').write_text(json.dumps(res,indent=2));print(res,flush=True)
if __name__=='__main__':main()
