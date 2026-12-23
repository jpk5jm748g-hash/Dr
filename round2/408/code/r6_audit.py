"""Complete cover topology audit, selected numerical replay, and EOS identity checks.
This is not independent full regeneration of every interval certificate."""
import json,csv,platform,sys
import numpy as np
import scipy
import eos as e
from r6_global import *
from r6_cycle import helm,comb
from r5_exergy import wall_coeff

def cover(z):
 flows=np.unique(z[:,:2],axis=0);assert flows[0,0]==4 and flows[-1,1]==36 and np.array_equal(flows[:-1,1],flows[1:,0]);
 for l,u in flows:
  zz=z[(z[:,0]==l)&(z[:,1]==u)];zz=zz[np.argsort(zz[:,2])];assert zz[0,2]==303.15 and zz[-1,3]==343.15 and np.array_equal(zz[:-1,3],zz[1:,2]) and np.all(zz[:,2]<zz[:,3])
 return len(flows)
def j(f):return json.loads((D/f).read_text())
def main():
 old=np.load(D/'r5_orc_cells.npz');new=np.load(D/'r6_orc_cells.npz');G=np.load(D/'r6_orc_ratios.npy');assert np.array_equal(new['Tlo'],old['Tlo']) and np.array_equal(new['Thi'],old['Thi']) and np.all(new['g']<=old['g']);assert np.array_equal(G[:-1,1],G[1:,0]) and G[0,0]==303.15 and G[-1,1]==340.179
 for a,b,rq,rd in G:
  ix=(new['Tlo']>=a)&(new['Thi']<=b);assert ix.any();assert rq>=div(iv(new['g'][ix]),iv(new['qlo'][ix]))[1].max() and rd>=div(iv(new['g'][ix]),iv(new['dlo'][ix]))[1].max()
 z=np.load(D/'r6_global_cover.npy');zz=np.load(D/'r6_exergy_cover.npy');assert cover(z)==201 and cover(zz)==201;assert z[:,4].max()==j('r6_global.json')['global_upper_W'] and zz[:,-1].max()==j('r6_exergy.json')['upper'];assert np.all(zz[:,5]>=0)
 print('PASS all 1218 EOS cells, 158 ratio groups, 201 flow boxes,',len(z),'power leaves and',len(zz),'exergy leaves: no cover gaps')
 # Direct recomputation for highest-power box; no claim of whole independent replay.
 l,u,a,b,v,_,_=z[z[:,4].argmax()];dg=np.load(D/'r3_frozen_dg.npy');model=FlowModel(l,u,'combined',dg,DUMMY);vr=caps(model,G)(a,b);assert abs(v-vr)<1e-6;print('PASS highest-power box replay',v,vr)
 # Direct selected exergy leaf replay from same formula, plus fluid lower bound.
 l,u,a,b,v,el,ratio=zz[zz[:,-1].argmax()];model,q,theta=wall_coeff(l,u,dg,DUMMY);assert el+1e-7>=exlower(model,a,b);assert ratio<=.523845;print('PASS maximum exergy leaf and fluid-exergy lower test',ratio)
 rows=list(csv.DictReader(open(D/'r6_robust_cover.csv')));rr=j('r6_robust.json');
 for r in rr:
  a=np.array([[float(row[k]) for k in ('flow_left','flow_right','return_left','return_right','upper_W')] for row in rows if row['case']==r['case']]);assert cover(a)==201 and len(a)==r['leaves'] and a[:,4].max()==r['upper_W'] and r['lower_W']<r['upper_W'];print('PASS adverse scenario cover',r['case'],len(a),r['upper_W'])
 f=j('r6_feasible.json');model,q,theta=wall_coeff(f['m'],f['m'],dg,DUMMY);x=f['return_K'];tw=add(iv(x),mul(sub(iv(348.15),iv(x)),iv(np.minimum(1,theta[1]))))[1];fac=sub(iv(1),div(iv(s.T0),iv(tw)))[1];eu=mul(mean(mul(mul(iv(q[1]),iv(fac)),sub(iv(348.15),iv(x)))),iv(8000.))[1];lb=float(lo(f['mean_net_lower_W']/eu));res=dict(feasible_power_lower_W=f['mean_net_lower_W'],wall_exergy_upper_W=float(eu),efficiency_lower=lb);(D/'r6_exergy_feasible.json').write_text(json.dumps(res,indent=2));assert lb>.183 and f['dry_exit_h_margin_Jkg']>0
 # Point-wise algebraic EOS comparison against independent archived direct state evaluator.
 rng=np.random.default_rng(6);err=0
 for T,d in zip(rng.uniform(305,340,32),rng.uniform(.045,.11,32)):
  p,h,ss,*_=e.state(float(T),float(d*e.DR));a=310.;z0,B,F,Dt=helm(iv(T),iv(d));ci=comb(iv(T),iv(a),z0,B,F);delta=h-a*ss;assert ci[0]-1e-6<=delta<=ci[1]+1e-6;err=max(err,abs(delta-float(np.mean(ci))))
 print('PASS 32 point-state Helmholtz identities, max absolute difference',err,'J/kg (numerical spot check)')
 goal=j('r6_goal.json');th=j('r6_thermal_rms.json');r=s.hydraulics(2000,14.,'combined')[0];expected=8000*16.94122314453125*th['total_normalized_rms_upper']**2/r;assert goal['quadratic_remainder_W']>=expected-1e-8 and goal['mean_heat_lower_W']>0 and goal['mean_heat_upper_W']<j('r5_thermal.json')['mean_heat_upper_W'];K=np.load(D/'r6_goal_kernel.npz');assert np.all(K['lower']>=0) and np.all(K['upper']>=K['lower']);print('PASS goal remainder, positive kernel enclosure arrays, heat enclosure arithmetic')
 print('Local environment:',platform.platform(),sys.version,'numpy',np.__version__,'scipy',scipy.__version__)
 print('LIMITS: inherited EOS and thermal primitive certificates; full structural audit and selected numerical replay, not independent replay of every generator; actual wall and empirical parameters unverified.')
if __name__=='__main__':main()
