"""Replay every R2 cover box without running the optimizer or EOS.
All interval computations assume IEEE binary64 round-to-nearest, gradual
underflow and no unsafe reassociation/fast-math. Frozen coefficient files
provide the inputs; thermodynamic/root and kernel construction errors are not
included in this replay. The original interval coefficient builder is in
continuous.py.
"""
from pathlib import Path
from collections import defaultdict
import csv,math,json
import numpy as np
from continuous import Model,iv,add,mul,sub,div,isum,mean,at,hi,lo
D=Path(__file__).resolve().parent.parent/'data'

def read(n):
    with open(D/n,newline='') as f:return list(csv.DictReader(f))
def main():
    rows=read('continuous_certificates.csv');cover=read('continuous_cover.csv');z=np.load(D/'continuous_frozen.npz');groups=defaultdict(list);nb=0
    for r in cover:groups[(r['mode'],r['objective'],int(float(r['flow_kg_s'])))].append(r)
    assert len(groups)==4*2*17 and len(rows)==8
    menu=[dict(zip(('qin','qout','wt','wp','t3'),a),denom=b,bt=c) for a,b,c in zip(z['menu_scalars'],z['menu_denom'],z['menu_bt'])]
    modes=['smooth','twist','conductive','combined'];objs=['power','wall_exergy'];gmax={};point={}
    for mode in modes:
        for m in range(4,37,2):
            pre=f'{mode}_{m}_';get=lambda k:z[pre+k]
            w=get('w');c=get('c');model=Model(float(m),mode,frozen=(w,c,float(get('ph')),float(get('pw')),menu));A=model.A;B=model.B;Ia,Ib=model.I
            assert np.all(np.isfinite(A)) and np.all(A[0]<=A[1]) and np.all(B[0]<=B[1]) and np.all(w>0) and np.all((0<c)&(c<1))
            rock=348.15;dc={}
            def den(x):
                if x not in dc:
                    d=sub(iv(rock),iv(x));T=add(iv(x),mul(iv(c),d));ee=mul(mul(iv(w),d),sub(iv(1),div(iv(293.15),T)));dc[x]=div(isum(ee),iv(w.shape[0]))
                return dc[x]
            for obj in objs:
                rr=sorted(groups[(mode,obj,m)],key=lambda r:float(r['left_K']));end=303.15;maxub=-math.inf
                for r in rr:
                    l,u,ub=map(float,[r['left_K'],r['right_K'],r['upper']]);assert l==end and u>l;end=u
                    # Independent cover traversal: maximize each affine branch at an endpoint, then take min and max.
                    left=at(A,B,l)[1];right=at(A,B,u)[1];idle=np.maximum(at(Ia,Ib,l)[1],at(Ia,Ib,u)[1]);p=mean(iv(np.maximum(idle,np.max(np.min(np.maximum(left,right),axis=-1),axis=-1))))[1]
                    if obj!='power':
                        dd=min(den(l)[0],den(u)[0]);assert dd>0;p=float(hi(p/dd)) if p>0 else 0.
                    assert p<=ub,(mode,obj,m,p,ub);maxub=max(maxub,ub);nb+=1
                assert end==343.15
                gmax[(mode,obj)]=max(gmax.get((mode,obj),-math.inf),maxub)
                row=next(r for r in rows if r['mode']==mode and r['objective']==obj)
                if m==int(float(row['flow_kg_s'])):
                    x=float(row['return_K']);assert 303.15<=x<=343.15
                    v=at(A,B,x);idle=at(Ia,Ib,x);p=mean(tuple(np.maximum(idle[i],np.max(np.min(v[i],axis=2),axis=1)) for i in range(2)))
                    if obj!='power':p=div(p,den(x))
                    point[(mode,obj)]=p
    for r in rows:
        k=r['mode'],r['objective'];lb,ub,gap,tol=map(float,[r['lower'],r['upper'],r['gap'],r['tolerance']]);p=point[k]
        assert lb<=p[0] and ub>=p[1] and ub>=gmax[k] and ub-lb<=tol and abs(ub-lb-gap)<1e-12
        print('PASS | complete interval cover, feasible lower bound, global upper bound |',*k,lb,ub)
    print('PASS | number of closed intervals independently replayed |',nb)
    print('SCOPE | frozen finite-time coefficients; fixed flow/evaporation menus; continuous return temperature only.')
if __name__=='__main__':main()
