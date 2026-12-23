"""Finite-menu maximin upper via one explicit adverse scenario, plus nominal
upper. No extension to continuous EOS uncertainty or site geology."""
import json,csv
import numpy as np
from pathlib import Path
import study as s
from r3_flow import FlowModel,make_menu
D=Path(__file__).resolve().parent.parent/'data'
def main():
 dg=np.load(D/'r3_frozen_dg.npy');prior=list(csv.DictReader(open(D/'r3_refined_flow_cover.csv')));base=make_menu();result=[];out=[]
 for case,geo,er,target in [('tight',.005,.0001,6900),('wide',.02,.001,6800)]:
  # Strictly inside declared rectangular uncertainty; use no kernel perturbation.
  key='r6_adverse_'+case;g,h,d=s.MODES['combined'];s.MODES[key]=(g*(1-.99*geo),h*(1-.99*geo),d*(1+.99*geo));menu=[]
  for c in base:
   z=c.copy();z['wt']=c['wt']*(1-.99*er);z['wp']=c['wp']*(1+.99*er);z['qout']=c['qout']+(c['wt']-z['wt'])+(z['wp']-c['wp']);assert abs(z['qout']/c['qout']-1)<er;menu.append(z)
  for i,r in enumerate(prior):
   l,u,nom=float(r['flow_left']),float(r['flow_right']),float(r['power_upper']);
   if nom<=target:out.append([case,l,u,303.15,343.15,nom]);continue
   model=FlowModel(l,u,key,dg,menu);stack=[(303.15,343.15,nom)]
   while stack:
    a,b,old=stack.pop();v=min(old,model.upper(a,b))
    if v>target and b-a>.078125:
     c=(a+b)/2;stack.extend([(a,c,v),(c,b,v)])
    else:out.append([case,l,u,a,b,v])
   if i%30==0:print(case,i,max(z[-1] for z in out if z[0]==case),flush=True)
  ub=max(z[-1] for z in out if z[0]==case);rb=next(float(r['guaranteed_W']) for r in csv.DictReader(open(D/'r4_robust_points.csv')) if r['case']==case and r['mode']=='combined');assert ub>=rb;result.append(dict(case=case,lower_W=rb,upper_W=ub,lower_over_upper=rb/ub,scenario=s.MODES[key],leaves=sum(z[0]==case for z in out)));print(result[-1],flush=True)
 with open(D/'r6_robust_cover.csv','w',newline='') as f:w=csv.writer(f);w.writerow(['case','flow_left','flow_right','return_left','return_right','upper_W']);w.writerows(out)
 (D/'r6_robust.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
