"""R2: outward-rounded optimization of a frozen-coefficient, discrete-time ORC model.
The certificate covers continuous return temperature, discrete flow/evaporation
menus. Thermal/EOS input rounding and continuum modeling errors are outside it.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
import heapq,itertools,csv,json,math
import numpy as np
import study as s
D=Path(__file__).resolve().parent.parent/'data'
EPS=np.finfo(float).eps
lo=lambda x: np.nextafter(x,-np.inf)
hi=lambda x: np.nextafter(x,np.inf)
def iv(x):
    x=np.asarray(x,dtype=float); return x,x
def add(a,b): return lo(a[0]+b[0]),hi(a[1]+b[1])
def neg(a): return -a[1],-a[0]
def sub(a,b): return add(a,neg(b))
def mul(a,b):
    p=np.broadcast_arrays(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]);return lo(np.minimum.reduce(p)),hi(np.maximum.reduce(p))
def div(a,b):
    assert np.all(b[0]>0);return mul(a,(lo(1/b[1]),hi(1/b[0])))
def isum(a,axis=None):
    # n-1 additions, |error| <= gamma_(n-1) n max |term|.
    # 4*n^2*eps safely dominates this (including tiny underflow), n*eps << 1.
    n=a[0].size if axis is None else a[0].shape[axis]
    assert n*EPS<.01
    mag=np.maximum(1,np.maximum(np.max(abs(a[0]),axis=axis),np.max(abs(a[1]),axis=axis)))
    err=hi((4*n*n*EPS)*mag)
    return lo(np.sum(a[0],axis=axis)-err),hi(np.sum(a[1],axis=axis)+err)
def mean(a,axis=None):
    n=a[0].size if axis is None else a[0].shape[axis];return div(isum(a,axis),iv(n))
def at(A,B,x):
    # x > 0; each exact affine line has its extremum at one of the endpoints.
    assert x>0
    return lo(lo(A[0]*x)+B[0]),hi(hi(A[1]*x)+B[1])
class Model:
    def __init__(self,m,mode,steps=120,axial=8,step=2,subdiv=32,frozen=None):
        self.m=m;self.mode=mode;self.rock=288.15+60;self.steps=steps;self.axial=axial;self.step=step;self.subdiv=subdiv
        if frozen is None:
            q,r,dp,ph,pw,*_=s.response(2000,float(m),mode,steps=steps,axial=axial)
            dz=s.ELL/axial; b=dz/(m/s.N*s.CP); ra=b/(-np.expm1(-b/r))
            self.w=(q*dz).reshape(steps,-1); self.c=(b*(np.cumsum(q,axis=1)-q)+ra*q).reshape(steps,-1)
            menu=s.cycles(step,subdiv)
        else:
            self.w,self.c,ph,pw,menu=frozen
        assert self.w.min()>0 and 0<self.c.min()<=self.c.max()<1
        aa=isum(iv(self.w),axis=1);C=iv(m*s.CP);assert np.all(aa[1]<C[0]); rock=iv(self.rock)
        H_a=neg(aa); H_b=add(mul(aa,rock),iv(ph));T_a=add(iv(1),div(H_a,C));T_b=div(H_b,C)
        I_a=mul(iv(-s.FAN),H_a);I_b=sub(sub(mul(iv(-s.FAN),H_b),iv(pw)),iv(s.FIX))
        self.I=(I_a,I_b)
        # Conservative full segment pinch (no interpolation in source temperature).
        maxhot=add(rock,div(iv(ph),C))[1]
        cc=[c for c in menu if lo(c['t3']+s.DTMIN)<=maxhot]
        self.cc=cc;self.menu=menu;self.ph=ph;self.pw=pw
        # gain = turbine-electric - ORC pump-electric + avoided trim/cooling duty.
        gain=[add(sub(mul(iv(s.ETA_G),iv(c['wt'])),div(iv(c['wp']),iv(s.ETA_M))),mul(iv(s.FAN),sub(iv(c['qin']),iv(c['qout'])))) for c in cc]
        assert min(g[0] for g in gain)>0
        shape=lambda x: (x[0][:,None],x[1][:,None])
        ha,hb,ta,tb,ia,ib=map(shape,[H_a,H_b,T_a,T_b,I_a,I_b])
        AA=[];BB=[]
        for c,g in zip(cc,gain):
            fac=div(g,iv(c['qin']));a1=add(I_a,mul(fac,H_a));b1=add(I_b,mul(fac,H_b))
            fac=div(mul(g,C),iv(c['denom']));a2=add(ia,mul(fac,ta));b2=add(ib,mul(fac,sub(sub(tb,iv(c['bt'])),iv(s.DTMIN))))
            AA.append(tuple(np.c_[a1[z],a2[z]] for z in range(2)));BB.append(tuple(np.c_[b1[z],b2[z]] for z in range(2)))
        self.A=tuple(np.stack([a[z] for a in AA],axis=1) for z in range(2));self.B=tuple(np.stack([a[z] for a in BB],axis=1) for z in range(2))
        self.wallweight=iv(self.w);self.wall_a=iv(self.c);self.wall_b=sub(iv(1),self.wall_a)
        self.pcache={};self.dcache={}
    def vals(self,x):
        if x not in self.pcache:
            a=at(self.A,self.B,x);i=at(*self.I,x)
            # max(0, minimum feasible positive ORC mass flow) translated by idle power.
            p=tuple(np.maximum(i[z],np.max(np.min(a[z],axis=2),axis=1)) for z in range(2))
            # Retain branch upper matrix only temporarily in interval bound; cache scalar power.
            self.pcache[x]=mean(p)
        return self.pcache[x]
    def denom(self,x):
        if x not in self.dcache:
            delta=sub(iv(self.rock),iv(x));wall=add(iv(x),mul(self.wall_a,delta))
            ex=mul(mul(self.wallweight,delta),sub(iv(1),div(iv(s.T0),wall)))
            self.dcache[x]=div(isum(ex),iv(self.steps))
        return self.dcache[x]
    def point(self,x,obj):
        p=self.vals(x)
        return p if obj=='power' else div(p,self.denom(x))
    def bound(self,l,u,obj):
        a=at(self.A,self.B,l)[1];b=at(self.A,self.B,u)[1];i=np.maximum(at(*self.I,l)[1],at(*self.I,u)[1]);
        p=mean(iv(np.maximum(i,np.max(np.min(np.maximum(a,b),axis=2),axis=1))))[1]
        if obj=='power':return float(p)
        # D(x) is concave: sum w*delta*(1-T0/(rock-(1-c)*delta)).
        # Positive endpoint values give lower bound over interval.
        den=min(self.denom(l)[0],self.denom(u)[0]); assert den>0
        return float(hi(p/den)) if p>0 else 0.
    def clear(self): self.pcache.clear();self.dcache.clear()
def search(models,obj,tol):
    heap=[];seq=itertools.count();best=(-np.inf,None,None,None);splits=0;leaves=[]
    a,b=303.15,343.15
    def sample(j,x):
        nonlocal best
        l,u=models[j].point(x,obj)
        if l>best[0]:best=(float(l),j,float(x),float(u))
    def push(j,l,u):
        ub=models[j].bound(l,u,obj)
        if ub>=best[0]:heapq.heappush(heap,(-ub,next(seq),j,l,u))
        else:leaves.append((j,l,u,ub))
    for j,model in enumerate(models):
        for x in (a,(a+b)/2,b):sample(j,x)
        push(j,a,b)
    while heap and -heap[0][0]-best[0]>tol:
        negub,_,j,l,u=heapq.heappop(heap)
        mid=(l+u)/2; assert l<mid<u
        sample(j,(l+mid)/2);sample(j,(mid+u)/2);sample(j,mid)
        push(j,l,mid);push(j,mid,u);splits+=1
        assert splits<100000
    lb,j,x,pu=best; ub=max(pu,lb,-heap[0][0] if heap else -np.inf)
    leaves.extend((j,l,u,-negub) for negub,_,j,l,u in heap)
    return dict(objective=obj,mode=models[j].mode,steps=models[j].steps,axial=models[j].axial,evap_step_C=models[j].step,pinch_subdivisions=models[j].subdiv,flow_kg_s=models[j].m,return_K=x,return_C=x-273.15,lower=lb,upper=ub,gap=ub-lb,splits=splits,flows=len(models),tolerance=tol),heap,leaves

def write(name,rows):
    with open(D/name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
    rows=[]; proofs=[]; cover=[]; frozen={}
    for mode in s.MODES:
        models=[Model(float(m),mode) for m in np.arange(4,37,2)]
        for model in models:
            prefix=f'{mode}_{int(model.m)}_'
            for key,val in [('w',model.w),('c',model.c),('ph',model.ph),('pw',model.pw)]:frozen[prefix+key]=val
        if 'menu_scalars' not in frozen:
            frozen['menu_scalars']=np.array([[c[k] for k in ('qin','qout','wt','wp','t3')] for c in models[0].menu]);frozen['menu_denom']=np.array([c['denom'] for c in models[0].menu]);frozen['menu_bt']=np.array([c['bt'] for c in models[0].menu])
        for obj,tol in [('power',.25),('wall_exergy',2e-5)]:
            row,heap,leaves=search(models,obj,tol); rows.append(row);print(row,flush=True)
            for j,l,u,ub in leaves: cover.append(dict(mode=mode,objective=obj,flow_kg_s=models[j].m,left_K=l,right_K=u,upper=ub))
            proofs.append({'result':row,'active_boxes':len(heap),'largest_active_bound':-heap[0][0] if heap else None})
            for model in models:model.clear()
        del models
    np.savez_compressed(D/'continuous_frozen.npz',**frozen);write('continuous_certificates.csv',rows);write('continuous_cover.csv',cover);(D/'continuous_proof_summary.json').write_text(json.dumps(proofs,indent=2))
if __name__=='__main__':main()
