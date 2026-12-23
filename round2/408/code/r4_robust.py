"""Common open-loop ORC dispatch for R3's declared uncertainty boxes.
No adaptive plant-state measurement required by the mathematical schedule.
Point search, not global robust optimization. Inherits frozen primitives.
"""
import csv,json
from pathlib import Path
import numpy as np
import study as s
from r3_flow import FlowModel,make_menu,lo,hi
from continuous import iv,add,sub,mul,div,mean
D=Path(__file__).resolve().parent.parent/'data'

def fixed(model,x):
    assert model.valid
    H=add(mul(model.A,sub(iv(348.15),iv(x))),model.ph); th=add(iv(x),div(H,model.C))
    idle=sub(sub(mul(iv(-s.FAN),H),model.pw),iv(s.FIX)); G=[]; flows=[]; U=[]
    for c in model.menu:
        er=model.eoserr if hasattr(model,'eoserr') else 0.; te=model.terr if hasattr(model,'terr') else 0.
        prop=lambda k:mul(iv(c[k]),(lo(1-er),hi(1+er)))
        bt=add(iv(c['bt']),(-te,te)); gg=add(sub(mul(iv(s.ETA_G),prop('wt')),div(prop('wp'),iv(s.ETA_M))),mul(iv(s.FAN),sub(prop('qin'),prop('qout')))); assert gg[0]>0
        cap1=div(H,prop('qin'))[0]; cap2=div(mul(model.C,sub(sub((th[0][:,None],th[1][:,None]),iv(s.DTMIN)),bt)),prop('denom'))[0].min(axis=1)
        flow=np.maximum(0,np.minimum(cap1,cap2)); gain=mul(iv(flow),gg)[0]
        flows.append(flow);G.append(gain)
    G=np.asarray(G); flows=np.asarray(flows); ix=G.argmax(axis=0); z=np.arange(len(ix)); value=add(idle,iv(G[ix,z]))[0]; lb=float(mean(iv(value))[0]); return lb,ix,flows[ix,z],value

def main():
    dg=np.load(D/'r3_frozen_dg.npy'); menu=make_menu(); rows=[];sched=[]
    for case,geo,k,e,t in [('tight',.005,.001,.0001,.01),('wide',.02,.005,.001,.05)]:
        for mode in ('smooth','conductive','combined'):
            params=[(float(lo(a*(1-geo))),float(hi(a*(1+geo)))) for a in s.MODES[mode]]; best=None
            for m in [12.,13.,14.,15.,16.,14.456775141656504]:
                model=FlowModel(m,m,mode,dg,menu,params,k,e,t);model.eoserr=e;model.terr=t
                for x in [float(v+273.15) for v in np.arange(55.,61.01,.5)]+[331.2087768554687]:
                    lb,ix,mo,val=fixed(model,x)
                    if best is None or lb>best[0]: best=(lb,m,x,ix.copy(),mo.copy(),val.copy(),model.upper(x,x))
            lb,m,x,ix,mo,val,ub=best
            # Compare with smooth upper under identical primary control (independent uncertainty).
            sm=[(float(lo(a*(1-geo))),float(hi(a*(1+geo)))) for a in s.MODES['smooth']];other=FlowModel(m,m,'smooth',dg,menu,sm,k,e,t); smooth_upper=other.upper(x,x)
            rows.append(dict(case=case,mode=mode,m=m,return_C=x-273.15,guaranteed_W=lb,adaptive_upper_W=ub,smooth_same_control_upper_W=smooth_upper,matched_control_gain_W=lb-smooth_upper,points=6*14))
            for n,(j,f,v) in enumerate(zip(ix,mo,val)):sched.append(dict(case=case,mode=mode,step=n,cycle_index=int(j),turbine_inlet_K=menu[j]['t3'],orc_kg_s=f,net_lower_W=v))
            print(rows[-1],flush=True)
    for name,items in [('r4_robust_points.csv',rows),('r4_open_loop_schedule.csv',sched)]:
        with open(D/name,'w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(items[0]));w.writeheader();w.writerows(items)
if __name__=='__main__':main()
