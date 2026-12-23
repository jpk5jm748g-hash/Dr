"""Independent cover topology/data audit, with deterministic selected-box numeric replay.
Use --full to replay every saved flow/return rectangle (more expensive).
"""
from pathlib import Path
from collections import defaultdict
import sys,csv,json,math
import numpy as np
from r3_flow import FlowModel,make_menu
from r3_refine import robust
D=Path(__file__).resolve().parent.parent/'data'
read=lambda n:list(csv.DictReader(open(D/n)))
def main():
    rows=read('r3_refined_flow_cover.csv');leaves=read('r3_return_cover.csv');groups=defaultdict(list)
    for a in leaves:groups[(float(a['flow_left']),float(a['flow_right']))].append(a)
    keys=sorted(groups);assert keys[0][0]==4. and keys[-1][1]==36.;assert all(a[1]==b[0] for a,b in zip(keys,keys[1:]))
    assert len(keys)==len(rows);assert all(x['physical']=='True' for x in rows)
    for r in rows:
        k=(float(r['flow_left']),float(r['flow_right']));g=sorted(groups[k],key=lambda a:float(a['return_left']));assert len(g)==int(r['return_leaves']);assert float(g[0]['return_left'])==303.15 and float(g[-1]['return_right'])==343.15
        assert all(float(a['return_right'])==float(b['return_left']) for a,b in zip(g,g[1:]));assert max(float(a['power_upper']) for a in g)==float(r['power_upper'])
    print('PASS complete flow and return cover:',len(keys),'flow boxes,',len(leaves),'return leaves; no gaps')
    dg=np.load(D/'r3_frozen_dg.npy');menu=make_menu();point=FlowModel(14.463198417704563,14.463198417704563,'combined',dg,menu);lb=point.lower(331.2355741946027);ub=max(float(r['power_upper']) for r in rows);assert lb<=ub and point.valid
    print('PASS feasible point recomputation, global finite-menu range',lb,ub,'gap W',ub-lb)
    sel=keys if '--full' in sys.argv else sorted(set(keys[i] for i in [0,len(keys)//4,len(keys)//2,3*len(keys)//4,len(keys)-1])|{(float(max(rows,key=lambda r:float(r['power_upper']))['flow_left']),float(max(rows,key=lambda r:float(r['power_upper']))['flow_right']))})
    n=0
    for k in sel:
        model=FlowModel(*k,'combined',dg,menu)
        for a in groups[k]:
            v=model.upper(float(a['return_left']),float(a['return_right']));assert abs(v-float(a['power_upper']))<1e-6;n+=1
    print('PASS numerical replay of',len(sel),'flow boxes and',n,'leaves', '(full)' if '--full' in sys.argv else '(selected, includes largest upper)')
    coarse=read('r3_flow_cover.csv');assert float(coarse[0]['flow_left'])==4 and float(coarse[-1]['flow_right'])==36;assert all(float(a['flow_right'])==float(b['flow_left']) for a,b in zip(coarse,coarse[1:]));assert all(r['positive_and_A_lt_C']=='True' for r in coarse)
    ev=max(coarse,key=lambda r:float(r['all_evap_upper']));m=FlowModel(float(ev['flow_left']),float(ev['flow_right']),'combined',dg,menu);e=max(m.all_evap_upper(float(a),float(b)) for a,b in zip(np.linspace(303.15,343.15,41)[:-1],np.linspace(303.15,343.15,41)[1:]));assert abs(e-float(ev['all_evap_upper']))<1e-6
    print('PASS all-temperature coarse partition structure and maximum-box replay, upper W',e)
    f=read('r3_finite.csv');q=read('r3_finite_certificate.csv');c=[r for r in f if r['mode']=='combined' and r['model']=='finite_3D'];assert len(c)==3;assert max(float(r['net_W']) for r in c)-min(float(r['net_W']) for r in c)<1e-7;assert max(float(r['heat_error_upper_W']) for r in q)<.024;assert max(float(r['inverse_residual']) for r in q)<3.01e-11
    print('PASS finite kernel order comparison and stored algebraic certificate consistency')
    rr=read('r3_robust.csv');r={(a['case'],a['mode']):a for a in rr};gain=float(r['tight','combined']['lower'])-float(r['tight','smooth']['upper']);cond=float(r['tight','conductive']['lower'])-float(r['tight','smooth']['upper']);assert gain>119.46 and cond>117.49
    print('PASS tight-box lower gains W',gain,cond)
    a=read('r3_evap.csv')[0];assert int(a['menu_count'])==129 and float(a['net_W'])>lb and float(a['net_W'])<e;print('PASS fine menu result consistency; exploratory only')
    print('Scope: structural complete cover audit, selected numerical replay unless --full, stored finite-matrix/uncertainty consistency; no interval EOS or continuum residual evaluation.')
if __name__=='__main__':main()
