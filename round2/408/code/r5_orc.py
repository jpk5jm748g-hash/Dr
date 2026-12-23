"""Continuous evaporation-cycle upper bounds from equilibrium EOS, not a flash solver.
Use necessary heat and bubble-point pinch constraints plus supporting enthalpy
lines at the exhaust pressure. Frozen primary thermal model (R3)."""
import csv,json,os
from pathlib import Path
import numpy as np
from r5_phase import exp,log,sq,powi,residual,iv,lo,hi,add,sub,mul,div,neg
import eos as e
import study as s
from r4_sat import try_cell
from scipy.optimize import brentq
from r3_flow import FlowModel
D=Path(__file__).resolve().parent.parent/'data'

def state(T,d):
 tau=div(iv(e.TR),T);lt=log(tau);ar=iv(0.);ard=iv(0.);art=iv(0.)
 for n,j,l,y in zip(e.N,e.D,e.L,e.TEXP):
  j,l=int(j),int(l);dl=powi(d,l) if l else iv(0.);u=mul(mul(iv(n),powi(d,j)),exp(sub(mul(iv(y),lt),dl)));A=sub(iv(j),mul(iv(l),dl));ar=add(ar,u);ard=add(ard,mul(u,A));art=add(art,mul(u,iv(y)))
 for n,j,y,be,ep,et,ga in zip(e.GN,e.GD,e.GT,e.BE,e.EP,e.ET,e.GA):
  j,y=int(j),int(y);de=sub(d,iv(ep));te=sub(tau,iv(ga));u=mul(mul(mul(iv(n),powi(d,j)),powi(tau,y)),exp(neg(add(mul(iv(et),sq(de)),mul(iv(be),sq(te))))));A=sub(iv(j),mul(iv(2*et),mul(d,de)));H=sub(iv(y),mul(iv(2*be),mul(tau,te)));ar=add(ar,u);ard=add(ard,mul(u,A));art=add(art,mul(u,H))
 aa=add(add(log(d),sub(iv(11.60865546),iv(17.6081648486994))),add(mul(sub(iv(10.3134499204439),iv(5.29450411)),tau),mul(iv(3.05956619),lt)))
 at=add(mul(sub(iv(10.3134499204439),iv(5.29450411)),tau),iv(3.05956619))
 for n,y in zip(e.IP,e.IT):
  w=mul(iv(y),tau);q=exp(neg(w));a=sub(iv(1.),q);aa=add(aa,mul(iv(n),log(a)));at=add(at,mul(iv(n),div(mul(w,q),a)))
 z=add(iv(1.),ard);p=mul(mul(mul(iv(e.DR),d),mul(iv(e.R),T)),z);h=mul(mul(div(iv(e.R),iv(e.M)),T),add(add(z,at),art));ss=mul(div(iv(e.R),iv(e.M)),sub(sub(add(at,art),aa),ar));return p,h,ss

def point_sat(T):
 r=try_cell(T,T);assert r is not None
 d=[div(exp((np.asarray(r[k+'lo']),np.asarray(r[k+'hi']))),iv(e.DR)) for k in ['L','V']]
 return d,state(iv(T),d[0]),state(iv(T),d[1])

def density_bracket(T,p,dl,du,n=27):
 # Both monotonic root bounds from simultaneous interval pressure tests.
 # Use two bisections, one for universal lower root and one upper root.
 def pr(x):return mul(mul(mul(iv(e.DR),iv(x)),mul(iv(e.R),T)),residual(T,iv(x))[1])
 assert np.all(pr(dl)[1]<p[0]) and np.all(pr(du)[0]>p[1])
 a,b=np.broadcast_arrays(dl,du);a=a.copy();b=b.copy();c=a.copy();d=b.copy()
 for _ in range(n):
  x=(a+b)/2;v=pr(x)[1]<p[0];a=np.where(v,x,a);b=np.where(v,b,x)
  x=(c+d)/2;v=pr(x)[0]>p[1];d=np.where(v,x,d);c=np.where(v,c,x)
 return a,d

def sat_cover():
 rows=list(csv.DictReader(open(D/'r4_saturation_cover.csv')));a=lambda k:np.array([float(r[k]) for r in rows]);T0=(a('T_left'),a('T_right'));dL0=div(exp((a('Llo'),a('Lhi'))),iv(e.DR));dV0=div(exp((a('Vlo'),a('Vhi'))),iv(e.DR));return T0,dL0,dV0

def covering(T,T0,d):
 # union bound over archived cells intersecting each target T interval
 l=np.searchsorted(T0[1],T[0],side='left');u=np.searchsorted(T0[0],T[1],side='right');assert np.all(l<u) and np.min(T[0])>=T0[0][0] and np.max(T[1])<=T0[1][-1]
 return (np.array([d[0][i:j].min() for i,j in zip(l,u)]),np.array([d[1][i:j].max() for i,j in zip(l,u)]))

def cycle_upper():
 T0,dl0,dv0=sat_cover();sel=(T0[1]>=303.15)&(T0[0]<=340.179);T=(np.maximum(T0[0][sel],303.15),np.minimum(T0[1][sel],340.179));dl=(dl0[0][sel],dl0[1][sel]);dv=(dv0[0][sel],dv0[1][sel]);p,_,_=state(T,dv);_,hl,_=state(T,dl)
 t3=add(T,iv(3.));dv3=covering(t3,T0,dv0)
 # For 3 K superheat the root is below the saturated vapour density.
 # The upper test may require a slightly higher density than the lowest
 # saturation density over the target cell: remain within certified 1.35 band.
 den3=density_bracket(t3,p,np.full_like(T[0],.0001),dv3[0]);_,h3,s3=state(t3,den3)
 # Point condenser saturation, and compressed liquid at 3 K subcooling.
 _,_,v=point_sat(s.TC);pc=v[0];p4=add(pc,iv(10000.));t1=iv(s.TC-3);d1=density_bracket(t1,pc,np.asarray(2.40),np.asarray(2.8));_,h1,s1=state(t1,d1)
 # Exhaust pressure inverse root. Certify by pressure signs at endpoints.
 guess=brentq(lambda t:e.sat(t)[0][0]-float(np.mean(p4)),s.TC,s.TC+3);a,b=guess-1e-5,guess+1e-5
 da,la,va=point_sat(a);db,lb,vb=point_sat(b);assert va[0][1]<p4[0] and vb[0][0]>p4[1]
 ts4=(a,b);dr4=covering((np.array([a]),np.array([b])),T0,dv0);_,hv4,sv4=state(ts4,dr4)
 # Narrower local density enclosure: monotone sat density NOT assumed;
 # use R4 parametric root proof directly on the smaller temperature cell.
 r=try_cell(a,b);assert r is not None;dr4=div(exp((r['Vlo'],r['Vhi'])),iv(e.DR));_,hv4,sv4=state(ts4,dr4)
 # Lower h4s by the supporting tangent at saturated vapor, plus superheated
 # stable anchors. Enthalpy as function of entropy is convex at fixed p4.
 h4lower=add(hv4,mul(ts4,sub(s3,sv4)))[0]
 for tr in np.arange(305.,346.,2.):
  if tr<=b:continue
  vv=covering((np.array([tr]),np.array([tr])),T0,dv0)[0][0]
  dd=density_bracket(iv(tr),p4,np.asarray(.0001),np.asarray(vv),25);_,hh,ss=state(iv(tr),dd);h4lower=np.maximum(h4lower,add(hh,mul(iv(tr),sub(s3,ss)))[0])
 # Isentropic pump work upper <= v1 (p2-pc)/eta_p; valid stable branch.
 dp=sub(add(p,iv(10000.)),pc);v1=div(iv(1.),mul(mul(iv(e.DR),iv(e.M)),d1));wpmax=div(mul(v1,dp),iv(s.ETA_P))[1];wpmin=div((np.maximum(0,dp[0]),np.maximum(0,dp[1])),mul(mul(mul(iv(e.DR),iv(3.5)),iv(e.M)),iv(s.ETA_P)))[0]
 # Work and heat upper/lower across continuous T cell; every feasible ORC
 # obeys the heat cap and the true (not discretized) bubble-point pinch.
 wt=mul(iv(s.ETA_T),sub(h3,iv(h4lower)))[1];g= sub(mul(add(iv(s.ETA_G),iv(s.FAN)),iv(wt)),mul(add(div(iv(1.),iv(s.ETA_M)),iv(s.FAN)),iv(wpmin)))[1];g=np.maximum(0,g)
 qlo=sub(sub(h3,h1),iv(wpmax))[0];dlo=sub(h3,hl)[0];assert np.min(qlo)>0 and np.min(dlo)>0
 # Merge adjacent temperature cells by outward extremal constants, with exact cover.
 # 0.25 K groups, endpoints not rounded inward.
 groups=[];i=0
 while i<len(g):
  j=i+1
  while j<len(g) and T[1][j]-T[0][i]<=.251:j+=1
  groups.append([T[0][i],T[1][j-1],float(g[i:j].max()),float(qlo[i:j].min()),float(dlo[i:j].min())]);i=j
 np.save(D/'r5_orc_groups.npy',np.array(groups));np.savez(D/'r5_orc_cells.npz',Tlo=T[0],Thi=T[1],g=g,qlo=qlo,dlo=dlo,den3lo=den3[0],den3hi=den3[1]);print('cycle cover',len(g),len(groups),'h1',h1,'p4',p4,'ts4',ts4,'gmax',g.max(),'qlo',qlo.min(),'dlo',dlo.min(),flush=True)

def global_upper():
 # Frozen R3 model, all continuous evaporation temperatures. Relax full
 # heater constraint to two necessary caps. Include idle and full shutdown.
 G=np.load(D/'r5_orc_groups.npy');dg=np.load(D/'r3_frozen_dg.npy');rows=list(csv.DictReader(open(D/'r3_refined_flow_cover.csv')));out=[]
 for j,r in enumerate(rows):
  l,u=float(r['flow_left']),float(r['flow_right']);m=FlowModel(l,u,'combined',dg,[dict(qin=1e5,qout=8e4,wt=2e4,wp=10.,denom=np.array([1e5]),bt=np.array([320.]),t3=323.)]);
  # For fixed m and return interval, upper affine endpoints of each of two caps.
  A=(m.A[0][:,None],m.A[1][:,None]);C=m.C;ph=m.ph;pw=m.pw
  g=iv(G[:,2]);rq=div(g,iv(G[:,3]));rd=div(g,iv(G[:,4]));hf=sub(rq,iv(s.FAN));hd=sub(rd,iv(s.FAN))
  a1=mul(hf,A);b1=sub(sub(mul(hf,ph),pw),iv(s.FIX));a2=sub(mul(hd,A),mul(rd,C));b2=sub(sub(add(mul(hd,ph),mul(mul(rd,C),sub(sub(iv(348.15),iv(s.DTMIN)),iv(G[:,0])))),pw),iv(s.FIX));ia=mul(iv(-s.FAN),A);ib=sub(sub(mul(iv(-s.FAN),ph),pw),iv(s.FIX));
  def upper(x,y):
   d=(sub(iv(348.15),iv(y))[0],sub(iv(348.15),iv(x))[1]);v1=add(mul(a1,d),b1)[1];v2=add(mul(a2,d),b2)[1];idle=add(mul(ia,d),ib)[1];v=np.maximum(idle[:,0],np.max(np.minimum(v1,v2),axis=1));assert np.max(np.abs(v))<1e7;return float(hi(v.mean()+1e-6))
  stack=[(303.15,343.15)];leaves=[]
  while stack:
   a,b=stack.pop();v=upper(a,b)
   if v>7600 and b-a>.15625:
    c=(a+b)/2;stack.extend([(a,c),(c,b)])
   else:leaves.append((a,b,v))
  out.extend([[l,u,a,b,v] for a,b,v in leaves]);
  if j%25==0:print('flow',j,'max',max(x[-1] for x in out),flush=True)
 np.save(D/'r5_orc_global_cover.npy',np.array(out));result=dict(flow_boxes=len(rows),return_leaves=len(out),global_upper_W=max(x[-1] for x in out),scope='R3 frozen primary model; all feasible continuous EOS evaporation temperatures; necessary heat and bubble pinch caps');(D/'r5_orc_global.json').write_text(json.dumps(result,indent=2));print(result,flush=True)
if __name__=='__main__':cycle_upper();global_upper()
