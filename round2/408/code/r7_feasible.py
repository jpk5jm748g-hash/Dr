"""Certify one continuous-EOS feasible fixed-cycle point for the frozen primary model.
Use equilibrium monotonicity and signs of interval-valued pressure/flash residuals."""
import json
from pathlib import Path
import numpy as np
import eos as e
import study as s
from r5_orc import state,point_sat,sat_cover,covering
from r5_phase import iv,lo,hi,add,sub,mul,div,exp
from r4_sat import try_cell
from r3_flow import FlowModel,make_menu
from scipy.optimize import brentq
D=Path(__file__).resolve().parent.parent/'data'
T0,dl0,dv0=sat_cover()
def prop(T,p,phase):
 # Numerical centers are only proposals; independently sign-check root boxes.
 t=float((T[0]+T[1])/2);pp=float((p[0]+p[1])/2);rho=e.tp(t,pp,phase)[3]/e.DR
 for w in [1e-7,1e-6,1e-5,1e-4,.001,.005,.02]:
  d=(rho-w,rho+w);assert d[0]>0
  pl=state(T,iv(d[0]))[0];pu=state(T,iv(d[1]))[0]
  cov=covering((np.array([T[0]]),np.array([T[1]])),T0,dl0 if phase=='L' else dv0)
  valid=(d[0]>.90*cov[1][0] and d[1]<3.5) if phase=='L' else d[1]<1.35*cov[0][0]
  # Confirm pressure is on stable branch by saturation endpoint signs, or
  # density entirely outside the saturation enclosure.
  outside=d[0]>cov[1][0] if phase=='L' else d[1]<cov[0][0]
  if not outside:
   rr=try_cell(float(T[0]),float(T[1]));
   if rr is not None:
    vv=div(exp((rr['Vlo'],rr['Vhi'])),iv(e.DR));ps=state(T,vv)[0];outside=(p[0]>ps[1]) if phase=='L' else (p[1]<ps[0])
  if valid and outside and pl[1]<p[0] and pu[0]>p[1]:return state(T,d),d
 raise RuntimeError(('TP bracket',T,p,phase,rho))
def flash(Tguess,p,target,idx,phase):
 for w in [1e-5,1e-4,.001,.005,.02,.05,.1,.2,.5,1.]:
  a,b=Tguess-w,Tguess+w
  A,_=prop(iv(a),p,phase);B,_=prop(iv(b),p,phase)
  if A[idx][1]<target[0] and B[idx][0]>target[1]:
   P,d=prop((a,b),p,phase);return (a,b),P,d
 raise RuntimeError(('flash',Tguess,target,idx,phase))
def offset(t,p):
 a,b=t-1e-5,t+1e-5
 _,_,v1=point_sat(a);_,_,v2=point_sat(b);assert v1[0][1]<p[0] and v2[0][0]>p[1]
 r=try_cell(a,b);assert r is not None
 d=[div(exp((r[k+'lo'],r[k+'hi'])),iv(e.DR)) for k in ['L','V']];return (a,b),state((a,b),d[0]),state((a,b),d[1])
def one(te,m,x,cycle_only=False):
 cn=s.cycle(te);_,l,v=point_sat(te);pe=v[0];_,_,vc=point_sat(s.TC);pc=vc[0];p2=add(pe,iv(10000.));p4=add(pc,iv(10000.));pe0=float(np.mean(pe));pc0=float(np.mean(pc));p20=pe0+10000;p40=pc0+10000
 t1=iv(s.TC-3);a1,d1=prop(t1,pc,'L');t2s0,_=e.at_p(p20,2,float(np.mean(a1[2])),s.TC-4,te,'L');t2s,a2s,d2s=flash(t2s0,p2,a1[2],2,'L');dp=sub(p2,pc);wp=div(dp,mul(mul(mul(iv(e.DR),iv(e.M)),iv(s.ETA_P)),(d1[0],d2s[1])));h2=add(a1[1],wp);t2,a2,_=flash(cn['t2'],pe,h2,1,'L');t3=iv(te+3);a3,_=prop(t3,pe,'V')
 ts40=brentq(lambda t:e.sat(t)[0][0]-p40,s.TC,s.TC+3);ts4,l4,v4=offset(ts40,p4)
 if a3[2][0]>v4[2][1]:
  t4s0,_,_=e.flash(p40,2,float(np.mean(a3[2])),ts40);_,a4s,_=flash(t4s0,p4,a3[2],2,'V');h4s=a4s[1]
 else:
  assert a3[2][0]>l4[2][1] and a3[2][1]<v4[2][0];h4s=add(l4[1],mul(ts4,sub(a3[2],l4[2])))
 wt=mul(iv(s.ETA_T),sub(a3[1],h4s));h4=sub(a3[1],wt);assert h4[0]>v4[1][1] # dry exit
 t4,a4,_=flash(cn['t4'],p4,h4,1,'V');t4c,a4c,_=flash(cn['t4c'],pc,h4,1,'V');ts20=brentq(lambda t:e.sat(t)[0][0]-p20,te,te+3);t2p0,_,_=e.flash(p20,1,float(np.mean(h2)),ts20);t2p,a2p,_=flash(t2p0,p2,h2,1,'L')
 qin=sub(a3[1],h2);qout=sub(h4,a1[1]);g=sub(mul(add(iv(s.ETA_G),iv(s.FAN)),wt),mul(add(div(iv(1.),iv(s.ETA_M)),iv(s.FAN)),wp));assert min(wp[0],wt[0],qin[0],qout[0],g[0])>0
 # Monotone heater partitions: first h=h2, then fixed T nodes; saturation
 # states handled separately, never call a single-phase solver at coexistence.
 hl=[h2[0]];bt=[];tl=np.linspace(t2[1],te,33);tv=np.linspace(te,te+3,9)
 for t in tl[:-1]:bt.append(float(t));a,_=prop(iv(float(t)),pe,'L');hl.append(a[1][0])
 bt.append(te);hl.append(l[1][0]);bt.append(te);hl.append(v[1][0]);
 for t in tv[1:-1]:bt.append(float(t));a,_=prop(iv(float(t)),pe,'V');hl.append(a[1][0])
 bt.append(te+3);assert len(bt)==len(hl)
 den=hi(a3[1][1]-np.array(hl));assert den.min()>0
 if cycle_only:return dict(te=te,t3=te+3.,qin=qin,qout=qout,wt=wt,wp=wp,denom=den,bt=np.array(bt))
 dg=np.load(D/'r3_frozen_dg.npy');model=FlowModel(m,m,'combined',dg,make_menu());assert model.valid
 H=add(mul(model.A,sub(iv(348.15),iv(x))),model.ph);th=add(iv(x),div(H,model.C));idle=sub(sub(mul(iv(-s.FAN),H),model.pw),iv(s.FIX));cap1=div(H,iv(qin[1]))[0];cap2=div(mul(model.C,sub(sub((th[0][:,None],th[1][:,None]),iv(s.DTMIN)),iv(np.array(bt)))),iv(den))[0].min(axis=1);flow=np.maximum(0,np.minimum(cap1,cap2));net=add(idle,mul(iv(flow),iv(g[0])))[0];LB=float(lo(net.mean()-1e-7))
 return dict(te_K=te,m=m,return_K=x,pump_work_Jkg=list(map(float,wp)),turbine_work_Jkg=list(map(float,wt)),heat_in_Jkg=list(map(float,qin)),gain_Jkg=list(map(float,g)),t2_K=list(map(float,t2)),t2p_K=list(map(float,t2p)),t4_K=list(map(float,t4)),t4c_K=list(map(float,t4c)),dry_exit_h_margin_Jkg=float(h4[0]-v4[1][1]),mean_net_lower_W=LB,pinch_segments=len(bt),orc_mass_min=float(flow.min()),orc_mass_max=float(flow.max()))

def run():
 from continuous import mean
 import csv
 cycles=[one(float(t),14.,331.,True) for t in np.arange(325.15,329.151,.5)];dg=np.load(D/'r3_frozen_dg.npy');dummy=[dict(qin=1e5,qout=8e4,wt=2e4,wp=10.,denom=np.array([1e5]),bt=np.array([320.]),t3=323.)];out=[];schedules=[]
 for case,geo,kerr,er,terr in [('nominal',0.,0.,0.,0.),('tight',.005,.001,.0001,.01),('wide',.02,.005,.001,.05)]:
  best=None
  for m in [12.,13.,14.,14.456775141656504,15.,16.]:
   params=[(float(lo(v*(1-geo))),float(hi(v*(1+geo)))) for v in s.MODES['combined']] if geo else None
   mod=FlowModel(m,m,'combined',dg,dummy,params,kerr);assert mod.valid
   for x in sorted(set(np.r_[np.arange(329.15,332.651,.25),330.2177,330.3,330.4,330.6,331.2087768554687])):
    H=add(mul(mod.A,sub(iv(348.15),iv(x))),mod.ph);th=add(iv(x),div(H,mod.C));idle=sub(sub(mul(iv(-s.FAN),H),mod.pw),iv(s.FIX));gains=[];flows=[]
    for c in cycles:
     prop=lambda key:mul(c[key],(lo(1-er),hi(1+er)));g=sub(mul(add(iv(s.ETA_G),iv(s.FAN)),prop('wt')),mul(add(div(iv(1.),iv(s.ETA_M)),iv(s.FAN)),prop('wp')));assert g[0]>0
     cap1=div(H,iv(prop('qin')[1]))[0];cap2=div(mul(mod.C,sub(sub((th[0][:,None],th[1][:,None]),iv(s.DTMIN)),add(iv(c['bt']),(-terr,terr)))),mul(iv(c['denom']),(lo(1-er),hi(1+er))))[0].min(axis=1);flow=np.maximum(0,np.minimum(cap1,cap2));gains.append(mul(iv(flow),iv(g[0]))[0]);flows.append(flow)
    gains=np.array(gains);flows=np.array(flows);idx=gains.argmax(axis=0);rr=np.arange(len(idx));power=add(idle,iv(gains[idx,rr]))[0];value=float(mean(iv(power))[0]);
    if best is None or value>best[0]:best=(value,m,float(x),idx,flows[idx,rr],power)
  value,m,x,idx,flows,power=best;entry=dict(case=case,lower_W=value,m=m,return_K=x,cycles=len(cycles),active_cycles=len(np.unique(idx)));out.append(entry);print(entry,flush=True)
  for i,(j,f,p) in enumerate(zip(idx,flows,power)):schedules.append([case,i,cycles[j]['te'],f,p])
 (D/'r7_feasible.json').write_text(json.dumps(out,indent=2));np.savez(D/'r7_feasible_cycles.npz',te=np.array([c['te'] for c in cycles]),qin=np.array([c['qin'] for c in cycles]),qout=np.array([c['qout'] for c in cycles]),wt=np.array([c['wt'] for c in cycles]),wp=np.array([c['wp'] for c in cycles]),denom=np.array([c['denom'] for c in cycles]),bt=np.array([c['bt'] for c in cycles]))
 with open(D/'r7_schedule.csv','w',newline='') as f:w=csv.writer(f);w.writerow(['case','step','evap_K','orc_kg_s','net_lower_W']);w.writerows(schedules)
if __name__=='__main__':run()
