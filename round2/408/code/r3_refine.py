"""Adaptive flow/return cover refinement and joint uncertainty enclosure."""
from pathlib import Path
import csv,json,sys
import numpy as np
import study as s
from r3_flow import FlowModel,make_menu,lo,hi
D=Path(__file__).resolve().parent.parent/'data'
def cover(model,lower,target=75.,min_width=.078125):
    stack=[(303.15,343.15)];leaves=[]
    while stack:
        a,b=stack.pop();v=model.upper(a,b)
        if v>lower+target and b-a>min_width:
            mid=(a+b)/2;stack.extend(((a,mid),(mid,b)));continue
        leaves.append((a,b,v))
    return leaves
def run_refinement():
    dg=np.load(D/'r3_frozen_dg.npy');menu=make_menu();lower=6846.256796977739
    orig=list(csv.DictReader(open(D/'r3_flow_cover.csv')));rows=[];details=[];count=0
    for r in orig:
        l,u=float(r['flow_left']),float(r['flow_right'])
        # Recompute every original box on the tighter return cover, and subdivide only high-upper boxes.
        model=FlowModel(l,u,'combined',dg,menu);leaves=cover(model,lower);ub=max(v for a,b,v in leaves)
        if ub>lower+110:
            m=(l+u)/2;sub=[(l,m),(m,u)]
        else:sub=[]
        for a,b in sub or [(l,u)]:
            if sub:model=FlowModel(a,b,'combined',dg,menu);leaves=cover(model,lower)
            ub=max(v for x,y,v in leaves)
            rows.append(dict(flow_left=a,flow_right=b,power_upper=ub,return_leaves=len(leaves),thermal_error=model.err,physical=model.valid));details.extend(dict(flow_left=a,flow_right=b,return_left=x,return_right=y,power_upper=v) for x,y,v in leaves)
        count+=1
        if count%40==0:print('refine',count,len(rows),max(r['power_upper'] for r in rows),flush=True)
    for name,data in [('r3_refined_flow_cover.csv',rows),('r3_return_cover.csv',details)]:
        with open(D/name,'w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    print('refined',len(rows),len(details),max(r['power_upper'] for r in rows),flush=True)
def robust():
    dg=np.load(D/'r3_frozen_dg.npy');menu=make_menu();rows=[];m=14.;x=331.2087768554687
    for case,geo,k,e,t in [('nominal',0.,0.,0.,0.),('tight',.005,.001,.0001,.01),('wide',.02,.005,.001,.05)]:
        for mode in ('smooth','conductive','combined'):
            params=[(float(lo(a*(1-geo))),float(hi(a*(1+geo)))) for a in s.MODES[mode]]
            a=FlowModel(m,m,mode,dg,menu,params,k,e,t)
            rows.append(dict(case=case,mode=mode,geometry_rel=geo,kernel_rel=k,eos_rel=e,temperature_abs_K=t,lower=a.lower(x),upper=a.upper(x,x),q_error=a.err,physical=a.valid))
        print('robust',case,rows[-3:],flush=True)
    with open(D/'r3_robust.csv','w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':
    if 'refine' in sys.argv:run_refinement()
    else:robust()
