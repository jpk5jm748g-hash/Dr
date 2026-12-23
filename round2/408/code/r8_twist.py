"""Marginal net-benefit bound for a common certified evaporation schedule.
Only frozen R3 primary + correlation coefficients, not fabricated transport."""
import json,csv,numpy as np
from r8_global import *

def main():
 dg=np.load(D/'r3_frozen_dg.npy');c=np.load(D/'r7_feasible_cycles.npz');p=json.loads((D/'r7_feasible.json').read_text())[0];m=p['m'];x=p['return_K'];rows=[v for v in csv.DictReader(open(D/'r7_schedule.csv')) if v['case']=='nominal'];idx=np.array([int(np.argmin(abs(c['te']-float(v['evap_K'])))) for v in rows]);assert len(idx)==120 and np.all(c['te'][idx]==[float(v['evap_K']) for v in rows]);res=[]
 for base in ['smooth','conductive']:
  a=FlowModel(m,m,base,dg,DUMMY);b=FlowModel(m,m,'combined',dg,DUMMY);assert a.valid and b.valid
  H=lambda model:add(mul(model.A,sub(iv(348.15),iv(x))),model.ph)
  H0,H1=H(a),H(b);dh=sub(H1,H0);dpw=sub(b.pw,a.pw);dQ=mul(sub(b.A,a.A),sub(iv(348.15),iv(x)))
  wt=tuple(c['wt'][idx].T);wp=tuple(c['wp'][idx].T);qin=tuple(c['qin'][idx].T);g=sub(mul(add(iv(s.ETA_G),iv(s.FAN)),wt),mul(add(div(iv(1.),iv(s.ETA_M)),iv(s.FAN)),wp));slope=sub(div(g,qin),iv(s.FAN));assert slope[0].min()>0
  th=add(iv(x),div(H0,a.C));bt=iv(c['bt'][idx]);den=iv(c['denom'][idx]);numer=mul(a.C,sub(sub((th[0][:,None],th[1][:,None]),iv(s.DTMIN)),bt));cap2=div(numer,den)[0].min(axis=1);assert cap2.min()>0 and H0[0].min()>0
  # Actual optimal ORC mass at baseline and enhanced H are both active;
  # all pinch affine slopes >=1/qin, so minimum shares that lower slope.
  assert dh[0].min()>0;gain=sub(mul(iv(slope[0]),iv(dh[0])),dpw);lb=float(mean(iv(gain[0]))[0]);r=dict(base=base,m=m,return_K=x,mean_extra_rock_heat_lower_W=float(mean(iv(dQ[0]))[0]),mean_extra_available_heat_lower_W=float(mean(iv(dh[0]))[0]),extra_primary_pump_upper_W=float(dpw[1]),min_marginal_net_heat_coefficient=float(slope[0].min()),mean_net_increment_lower_W=lb,baseline_min_feasible_ORC_kg_s=float(cap2.min()));res.append(r);print(r,flush=True)
 (D/'r8_twist.json').write_text(json.dumps(res,indent=2))
if __name__=='__main__':main()
