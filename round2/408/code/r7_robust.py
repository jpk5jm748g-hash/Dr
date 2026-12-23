"""Continuous-EOS maximin bounds for explicitly extended R4 uncertainty.
One adverse geometry with the nominal EOS suffices for a robust upper;
intersect its local upper with the nominal scenario's local upper."""
import json,csv
from r7_global import *

def run():
 G=np.load(D/'r7_orc_ratios.npy');dg=np.load(D/'r3_frozen_dg.npy');z=np.load(D/'r7_cover.npy');f=json.loads((D/'r7_feasible.json').read_text());res=[];out=[]
 for case,geo,target in [('tight',.005,7080.),('wide',.02,7020.)]:
  key='r7_adverse_'+case;g,h,d=s.MODES['combined'];s.MODES[key]=(g*(1-.99*geo),h*(1-.99*geo),d*(1+.99*geo));ub=-np.inf;count=0
  for l,u in np.unique(z[:,:2],axis=0):
   zz=z[(z[:,0]==l)&(z[:,1]==u)];p=zz[:,4].copy();mask=p>target
   if mask.any():
    model=FlowModel(float(l),float(u),key,dg,DUMMY);upper=make_upper(model,G)
    for i in np.flatnonzero(mask):p[i]=min(p[i],upper(float(zz[i,2]),float(zz[i,3])));count+=1
   ub=max(ub,float(p.max()));out.extend([[case,l,u,a,b,v] for a,b,v in zip(zz[:,2],zz[:,3],p)])
  lb=next(x['lower_W'] for x in f if x['case']==case);r=dict(case=case,lower_W=lb,upper_W=ub,lower_over_upper=lb/ub,adverse_geometry=s.MODES[key],recomputed_leaves=count,total_leaves=len(z));assert ub>=lb;res.append(r);print(r,flush=True)
 (D/'r7_robust.json').write_text(json.dumps(res,indent=2));
 with open(D/'r7_robust_cover.csv','w',newline='') as f:w=csv.writer(f);w.writerow(['case','flow_left','flow_right','return_left','return_right','upper_W']);w.writerows(out)
if __name__=='__main__':run()
