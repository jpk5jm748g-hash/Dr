"""Structural replay of R5 covers and deterministic design/economic implications.
Full interval generation is in r5_phase, r5_orc, r5_feasible, r5_thermal."""
import csv,json,math
from pathlib import Path
import numpy as np
import study as s
from r5_orc import sat_cover,state,point_sat
from r5_phase import residual,iv,add,sub,mul,div,exp,log,sq,powi,neg
from r5_feasible import prop
D=Path(__file__).resolve().parent.parent/'data'

def thermal_pressure_factor(T,d):
 # (dp/dT)_rho/(rho R) = 1+D ar - D tau ar_tau.
 tau=div(iv(s.TR),T);lt=log(tau);z=iv(1.);import eos as e
 for n,j,l,y in zip(e.N,e.D,e.L,e.TEXP):
  j,l=int(j),int(l);dl=powi(d,l) if l else iv(0.);u=mul(mul(iv(n),powi(d,j)),exp(sub(mul(iv(y),lt),dl)));A=sub(iv(j),mul(iv(l),dl));z=add(z,mul(mul(u,A),iv(1-y)))
 for n,j,y,be,ep,et,ga in zip(e.GN,e.GD,e.GT,e.BE,e.EP,e.ET,e.GA):
  j,y=int(j),int(y);de=sub(d,iv(ep));te=sub(tau,iv(ga));u=mul(mul(mul(iv(n),powi(d,j)),powi(tau,y)),exp(neg(add(mul(iv(et),sq(de)),mul(iv(be),sq(te))))));A=sub(iv(j),mul(iv(2*et),mul(d,de)));H=sub(iv(y),mul(iv(2*be),mul(tau,te)));z=add(z,mul(mul(u,A),sub(iv(1.),H)))
 return z

def pump_path():
 # Enclose whole pump isentrope using monotone entropy in a verified liquid
 # rectangle. T at fixed p stays below 301 K for this selected cycle.
 _,_,v1=point_sat(s.TC);pc=v1[0];_,_,v2=point_sat(326.15);p2=add(v2[0],iv(1e4));P=(pc[0],p2[1]);tmin,tmax=300.125,301.
 _,_,vv=point_sat(tmax);assert vv[0][1]<pc[0]
 # Entire pressure rectangle roots lie in [2.40,2.46] by direct signs.
 pmin=state((tmin,tmax),iv(2.40))[0];pmax=state((tmin,tmax),iv(2.46))[0]
 # Direct temperature interval may be wide; partition and check all pieces.
 t=np.linspace(tmin,tmax,33);T=(t[:-1],t[1:]);pl=state(T,iv(2.40))[0];pu=state(T,iv(2.46))[0];assert np.max(pl[1])<P[0] and np.min(pu[0])>P[1]
 d=np.linspace(2.40,2.46,65);tt=(np.repeat(T[0],64),np.repeat(T[1],64));dd=(np.tile(d[:-1],32),np.tile(d[1:],32));v=thermal_pressure_factor(tt,dd)[0];assert v.min()>0
 a1,_=prop(iv(s.TC-3),pc,'L');amin,_=prop(iv(tmin),pc,'L');amax,_=prop(iv(tmax),p2,'L');assert amin[2][1]<a1[2][0] and amax[2][0]>a1[2][1]
 return float(v.min())

def main():
 j=lambda f:json.loads((D/f).read_text());ph=j('r5_phase.json');orc=j('r5_orc_global.json');th=j('r5_thermal.json');f=j('r5_feasible.json');assert ph['fail']==[] and sum(ph['density_region_counts'])==343625 and min(ph['minimum_K'],ph['minimum_cv_over_R'],ph['minimum_mid_gap'])>0
 c=np.load(D/'r5_orc_cells.npz');assert c['Tlo'][0]==303.15 and c['Thi'][-1]==340.179 and np.array_equal(c['Thi'][:-1],c['Tlo'][1:]) and min(c['qlo'].min(),c['dlo'].min())>0
 G=np.load(D/'r5_orc_groups.npy');assert G[0,0]==303.15 and G[-1,1]==340.179 and np.array_equal(G[:-1,1],G[1:,0]);
 for a,b,g,q,d in G:
  ix=(c['Tlo']>=a)&(c['Thi']<=b);assert ix.any() and g>=c['g'][ix].max() and q<=c['qlo'][ix].min() and d<=c['dlo'][ix].min()
 z=np.load(D/'r5_orc_global_cover.npy');flows=np.unique(z[:,:2],axis=0);assert flows[0,0]==4 and flows[-1,1]==36 and np.array_equal(flows[:-1,1],flows[1:,0]);
 for a,b in flows:
  zz=z[(z[:,0]==a)&(z[:,1]==b)];zz=zz[np.argsort(zz[:,2])];assert zz[0,2]==303.15 and zz[-1,3]==343.15 and np.array_equal(zz[:-1,3],zz[1:,2])
 assert len(z)==orc['return_leaves'] and len(flows)==orc['flow_boxes'] and z[:,-1].max()==orc['global_upper_W'] and f['mean_net_lower_W']>0 and f['dry_exit_h_margin_Jkg']>0
 pT=pump_path();assert th['mean_heat_lower_W']>0 and th['total_K_upper']<5.668
 prior=np.genfromtxt(D/'r3_refined_flow_cover.csv',delimiter=',',names=True);nominal=float(prior['power_upper'].max());rob=list(csv.DictReader(open(D/'r4_robust_points.csv')));rb={r['case']:float(r['guaranteed_W']) for r in rob if r['mode']=='combined'};assert all(v<nominal for v in rb.values())
 # Use undisc. energy upper only: mean power bound does NOT directly bound
 # discounted energy by an annuity at that same mean (timing matters).
 # Discounted total generation <= undiscounted energy upper.
 capex=float(next(r['capex_USD'] for r in csv.DictReader(open(D/'economics.csv')) if r['depth_m']=='2000' and r['drilling_USD_m']=='400.0'));energy=orc['global_upper_W']/1000*8766*30
 # 7% discount assumed for annual O&M; lower bound with undiscounted generation denominator.
 annuity=sum(1.07**(-n) for n in range(1,31));om=.025*capex;lcoe_floor=capex/energy;lcoe_om_floor=(capex+om*annuity)/energy
 derived=dict(nominal_finite_menu_global_upper_W=nominal,tight_robust_lower_W=rb['tight'],wide_robust_lower_W=rb['wide'],tight_maximin_gap_W=nominal-rb['tight'],wide_maximin_gap_W=nominal-rb['wide'],tight_lower_over_upper=rb['tight']/nominal,wide_lower_over_upper=rb['wide']/nominal,continuous_EOS_gap_W=orc['global_upper_W']-f['mean_net_lower_W'],continuous_EOS_lower_over_upper=f['mean_net_lower_W']/orc['global_upper_W'],pump_thermal_pressure_factor_lower=pT,annual_hours=8766,undiscounted_energy_upper_kWh=energy,capex_scenario_USD=capex,capex_only_lcoe_floor_USD_kWh=lcoe_floor,discounted_cost_conservative_lcoe_floor_USD_kWh=lcoe_om_floor)
 (D/'r5_derived.json').write_text(json.dumps(derived,indent=2));print('PASS structural complete phase generation (stored counts); all 1218 evaporation cells, 158 groups, 201 flow boxes and all return leaves; selected fixed-cycle pump path and dry exhaust; continuum arithmetic; robust minimax sandwich and conservative cost lower bounds');print(json.dumps(derived,indent=2));print('Scope: full phase, ORC, continuum generators ran separately. Structural audit not independent full replay. No field data or external solver.')
if __name__=='__main__':main()
