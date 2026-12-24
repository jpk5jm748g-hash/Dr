#!/usr/bin/env python3
"""Uniform threshold drift/RTN budget and mission-risk interface; conditional model only."""
from transport import *
import transport
V=band('.309','.311'); w=band('.391','.395');e=I('.0007');a=I('.19')*V;l=I('.2')*V;delta=I('.001');k=I('5e-9')
def test(r,collect=False):
 rows=[]
 for i in range(273*8,350*8):
  T=band(i/8,(i+1)/8);jm=lambda g,lo,d,A=ai:fd(g,lo,d,T,A,r);jp=lambda g,lo,d,A=ai:fd(g,lo,d,T,A,-r)
  off=axi*T/I(300)*iv.exp((-vi+r)/(ni*U(T)))
  H=jm(V-l,Z,a)-jp(l,Z,V-a)-off-k
  Wd=jm(w,e,a-e,axi)-jp(V,Z,V-a)-k
  Wu=jm(V-l,Z,a)+jm(w,V-a,a-e,axi)-jp(l,Z,V-a)-k
  if not all(pos(q) for q in [H,Wd,Wu]):return None
  t=ci*(V-a+2*delta)*(1/Wd+1/Wu)
  if not bool(t.b<I('1e-7').a):return None
  rows.append(dict(Tlo=i/8,Thi=(i+1)/8,hold_A=lower(H),write_down_A=lower(Wd),write_up_A=lower(Wu),write_ns=upper(t)*1e9))
 return rows
# Fixed declared admissible guard and a 100 ns write deadline. Bisection finds passing sufficient radius (failure of sufficient test is not physical failure).
lo=24000;hi=40000;assert test(I(lo)/I(1000000));assert test(I(hi)/I(1000000)) is None
while hi-lo>10:
 m=(hi+lo)//2
 if test(I(m)/I(1000000)) is None:hi=m
 else:lo=m
rows=test(I(lo)/I(1000000));assert rows;dump('r04_aging_pvt.csv',rows)
# Certify isolated read FD conditions at a conservative additional 1 mV. No extra current K in read path.
transport.rr=I('.025');read=[]
for i in range(273*8,350*8):
 T=band(i/8,(i+1)/8); d=transport.certify(V,T,w,'8T',8,'.2',write_eps=e);d.update(Tlo=i/8,Thi=(i+1)/8);read.append(d)
dump('r04_aged_read.csv',read)
# Conditional per-window probability of voltage excursion by continuous martingale; use union bound for a finite mission.
# Allocate additional unmodelled charge jumps via deterministic total variation budget j=0.25mV equivalent, leaving 0.75mV continuous margin.
jump=I('.00025');N=2**20;target=I('1e-9');tau=I('1.1e-6');out=[]
for Hn in [1,10**6,10**12]:
 D=(delta-jump)**2/(2*tau*iv.log(I(4*N*Hn)/target))
 out.append(dict(windows=Hn,D_V2_s=lower(D),jump_budget_C=lower(ci*jump),jump_budget_elementary_charges=lower(ci*jump/I('1.602176634e-19'))))
res=dict(guard_radius_pass_uV=lo,next_test_not_certified_uV=hi,extra_threshold_drift_uV=lo-24000,bins=len(rows),max_write_ns=max(d['write_ns'] for d in rows),min_hold_A=min(d['hold_A'] for d in rows),aged_read_pass=sum(d['certified'] for d in read),aged_read_bins=len(read),read_radius_uV=25000,mission_budget=out,scope='time-varying threshold in declared box; V,T,W within fixed bin per mission; extra 5 nA storage current; jump bound deterministic total variation per window; read certificate excludes extra read-path current; non-certified sufficient criterion is not counterexample')
(DATA/'r04_aging.json').write_text(json.dumps(res,indent=2));print(res)
