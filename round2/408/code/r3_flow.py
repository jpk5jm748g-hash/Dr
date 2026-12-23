"""Continuous-flow certificate for frozen R2 kernel and finite EOS menu.
Interval hydraulic correlation, residual majorant, and complete flow/return cover.
No claim of interval validation of the frozen kernel/EOS or continuum equations.
"""
from pathlib import Path
import os,csv,heapq,math,json
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np
from mpmath import iv as mp
from numba import njit
import study as s
from continuous import iv,add,sub,mul,div,neg,isum,mean,lo,hi
D=Path(__file__).resolve().parent.parent/'data'
mp.dps=40
M=lambda x:mp.mpf(float(x))
def bounds(x):return float(np.nextafter(float(x.a),-np.inf)),float(np.nextafter(float(x.b),np.inf))
def hydraulic(l,u,mode,params=None):
    m=mp.mpf([float(l),float(u)]);grout,enh,drag=map(M,s.MODES[mode]) if params is None else [mp.mpf([float(a),float(b)]) for a,b in params];pi=mp.pi
    def f(m,d):
        v=m/(M(s.RHO)*pi*d*d/4);re=M(s.RHO)*v*d/M(s.MU)
        f=(-M(1.8)*mp.log10((M(1e-5)/d/M(3.7))**M(1.11)+M(6.9)/re))**-2
        pr=M(s.CP)*M(s.MU)/M(s.KW);nu=(f/8)*(re-1000)*pr/(1+M(12.7)*mp.sqrt(f/8)*(pr**(M(2)/3)-1));return v,f,nu
    v,f1,nu=f(m/4,M(s.DI));vv,fv,_=f(m,M(s.DV))
    r=1/(pi*M(s.KW)*nu*enh)+mp.log(M(s.DO)/M(s.DI))/(2*pi*45)+mp.log(2*M(s.RB)/M(s.DO))/(2*pi*grout)
    dp=(drag*f1*M(s.ELL)/M(s.DI)+10)*M(s.RHO)*v*v/2+(fv*4000/M(s.DV)+12)*M(s.RHO)*vv*vv/2+30000
    ph=dp*m/M(s.RHO);b=M(250)*4/(m*M(s.CP))
    # ra monotone in both arguments, avoid interval dependency.
    bl,bu=bounds(b);rl,ru=bounds(r)
    def ra(b,r):return M(b)/(1-mp.exp(-M(b)/M(r)))
    return (bounds(ra(bl,rl))[0],bounds(ra(bu,ru))[1]),(bl,bu),bounds(ph),bounds(ph/M(s.ETA_W))
@njit(cache=True)
def majorant(eps,b,d,beta):
    nt,nx=eps.shape;e=np.zeros_like(eps)
    for i in range(nt):
        for j in range(nx):
            z=eps[i,j]
            for k in range(j):z+=b*e[i,k]
            for k in range(i):z+=d[i-k]*e[k,j]
            # <= 130 positive products/additions; margin dominates gamma_(260).
            e[i,j]=np.nextafter((z/beta)*(1+1e-12),np.inf)
    return e
class FlowModel:
    def __init__(self,l,u,mode,dg,menu,params=None,kerr=0.,eoserr=0.,terr=0.):
        self.l=l;self.u=u;self.mode=mode;self.C=mul((l,u),iv(s.CP));self.ra,self.b,self.ph,self.pw=hydraulic(l,u,mode,params)
        m=(l+u)/2;q,r,dp,ph,pw,*_=s.response(2000,m,mode)
        b=250/(m/4*s.CP);ra=b/-np.expm1(-b/r)
        # Recompute the residual independently of the response inverse.
        v=np.max(abs(q),axis=2);prefix=np.cumsum(v,axis=1)-v
        qr=ra*q+b*(np.cumsum(q,axis=1)-q)
        for i in range(120):qr[i]+=np.einsum('ijk,ilk->lj',dg[:i+1][::-1],q[:i+1])
        abs_sum=(abs(ra)+8*abs(b)+np.sum(np.max(np.sum(abs(dg),axis=2),axis=1)))*float(v.max())
        assert abs_sum<1000 and np.max(abs(qr-1))<1e-9
        # <1000 products/additions per residual, abs sum <1000. 1e-8 includes roundoff.
        residual=1e-8
        da=max(abs(self.ra[0]-ra),abs(self.ra[1]-ra));db=max(abs(self.b[0]-b),abs(self.b[1]-b))
        d0=isum(iv(dg),axis=2)[1].max(axis=1)
        # Independent relative perturbation of every nonnegative kernel entry.
        eps=hi((residual+hi(da)*v+hi(db)*prefix+kerr*float(isum(iv(d0))[1])*v.max())*(1+1e-12))
        diag=np.diag(dg[0]);off=dg[0].copy();np.fill_diagonal(off,0.)
        beta=float(np.min(sub(add(iv(self.ra[0]),mul(iv(diag),sub(iv(1.),iv(kerr)))),mul(isum(iv(off),axis=1),add(iv(1.),iv(kerr))))[0]));assert beta>0
        d=mul(iv(d0),add(iv(1.),iv(kerr)))[1]
        e=majorant(eps,self.b[1],d,beta)
        self.err=float(e.max());aa=mul(isum(iv(q.reshape(120,-1)),axis=1),iv(250.));err=mul(isum(iv(e),axis=1),iv(1000.))[1]
        self.A=sub(aa,iv(err))[0],add(aa,iv(err))[1]
        # Bounds on exact thermal solution for this box. Do not require all designs to be physically feasible for upper bound.
        self.qmin=float(np.min(q-e[:,:,None]));self.valid=self.qmin>0 and np.max(self.A[1])<self.C[0]
        self.menu=menu;self.cache={}
        # Frozen ORC input menu. Power branches in delta = rock - return K.
        shape=lambda a:(a[0][:,None],a[1][:,None]);A=shape(self.A);ca=iv(0.);aa=[];bb=[]
        idleA=mul(iv(-s.FAN),self.A);idleB=sub(sub(mul(iv(-s.FAN),self.ph),self.pw),iv(s.FIX));self.idle=(idleA,idleB)
        for c in menu:
            def prop(key):return mul(iv(c[key]),(lo(1-eoserr),hi(1+eoserr))) if eoserr else iv(c[key])
            bt=add(iv(c['bt']),(-terr,terr))
            g=add(sub(mul(iv(s.ETA_G),prop('wt')),div(prop('wp'),iv(s.ETA_M))),mul(iv(s.FAN),sub(prop('qin'),prop('qout'))))
            assert g[0]>0
            h=div(g,prop('qin'));hf=sub(h,iv(s.FAN));a1=mul(hf,self.A);b1=sub(sub(mul(hf,self.ph),self.pw),iv(s.FIX))
            h=div(g,prop('denom'));hf=sub(h,iv(s.FAN));a2=sub(mul(hf,A),mul(h,self.C));b2=sub(sub(add(mul(hf,self.ph),mul(mul(h,self.C),sub(sub(iv(348.15),bt),iv(s.DTMIN)))),self.pw),iv(s.FIX))
            aa.append(tuple(np.c_[a1[z],a2[z]] for z in range(2)));bb.append(tuple(np.c_[np.full(120,b1[z]),np.broadcast_to(b2[z],a2[z].shape)] for z in range(2)))
        self.a=tuple(np.stack([v[z] for v in aa],axis=1) for z in range(2));self.b0=tuple(np.stack([v[z] for v in bb],axis=1) for z in range(2))
    def endpoint(self,x):
        # Cache upper endpoint arrays for branch-and-bound; delta >= 0.
        if x not in self.cache:
            d=sub(iv(348.15),iv(x));a=add(mul(self.a,d),self.b0);i=add(mul(self.idle[0],d),self.idle[1]);self.cache[x]=(a[1],i[1])
        return self.cache[x]
    def upper(self,l,u):
        a,i=self.endpoint(l);b,j=self.endpoint(u)
        return float(mean(iv(np.maximum(np.maximum(i,j),np.max(np.min(np.maximum(a,b),axis=2),axis=1))))[1])
    def lower(self,x):
        assert self.valid
        d=sub(iv(348.15),iv(x));a=add(mul(self.a,d),self.b0);i=add(mul(self.idle[0],d),self.idle[1]);return float(mean(iv(np.maximum(i[0],np.max(np.min(a[0],axis=2),axis=1))))[0])
    def all_evap_upper(self,l,u):
        # Universal relaxation for all evaporation temperatures; condenser-side minimum heat rejection T=300.15 K.
        # H>=0, at all feasible points. Right Riemann sum of increasing shifted-exergy integrand.
        Hhi=add(mul(self.A,sub(iv(348.15),iv(l))),self.ph)[1]
        Hlo=add(mul(self.A,sub(iv(348.15),iv(u))),self.ph)[0]
        # A may have negative lower enclosure, but feasible candidates require nonnegative extraction.
        Hhi=np.maximum(Hhi,0);Hlo=np.maximum(Hlo,self.ph[0]);C=self.C[0]
        W=0.
        for j in range(1,33):
            T=sub(add(iv(u),div(mul(iv(Hhi),iv(j/32)),iv(C))),iv(s.DTMIN));f=np.maximum(0,sub(iv(1),div(iv(300.15),T))[1]);W=add(iv(W),mul(iv(Hhi),iv(f/32)))[1]
        p=sub(sub(sub(mul(add(iv(s.ETA_G),iv(s.FAN)),iv(W)),mul(iv(s.FAN),iv(Hlo))),iv(self.pw[0])),iv(s.FIX))[1]
        return float(mean(iv(p))[1])

def make_menu():
    f=np.load(D/'continuous_frozen.npz');
    menu=[]
    for row,den,bt in zip(f['menu_scalars'],f['menu_denom'],f['menu_bt']):
        c=dict(zip(('qin','qout','wt','wp','t3'),row));c.update(denom=den,bt=bt);menu.append(c)
    return menu

def main():
    dg=np.diff(s.kernel(np.arange(121)*30*s.YEAR/120,2.7,2.4e6,100.),axis=0);np.save(D/'r3_frozen_dg.npy',dg);menu=make_menu();rows=[];summary=[]
    for mode in ('combined',):
        p=FlowModel(14.463198417704563,14.463198417704563,mode,dg,menu);x=331.2355741946027;lower=p.lower(x);print('point',lower,p.err,flush=True)
        # Full fixed partition; recursively split return intervals only while an upper is material.
        # Full flow domain covered independently of local optimizer. Tolerance is a stopping target, not asserted.
        for l,u in zip(np.linspace(4,36,161)[:-1],np.linspace(4,36,161)[1:]):
            model=FlowModel(float(l),float(u),mode,dg,menu);stack=[(303.15,343.15)];ub=-np.inf;ev=-np.inf;leaves=0
            while stack:
                a,b=stack.pop();v=model.upper(a,b)
                if v>lower+120 and b-a>.3125:
                    mid=(a+b)/2;stack.extend(((a,mid),(mid,b)));continue
                ub=max(ub,v);leaves+=1
            # independent all-evaporation bound on a complete, finer return partition.
            for a,b in zip(np.linspace(303.15,343.15,41)[:-1],np.linspace(303.15,343.15,41)[1:]):ev=max(ev,model.all_evap_upper(float(a),float(b)))
            rows.append(dict(mode=mode,flow_left=l,flow_right=u,power_upper=ub,all_evap_upper=ev,leaves=leaves,solution_error=model.err,positive_and_A_lt_C=model.valid))
            if len(rows)%40==0:print('boxes',len(rows),'max',max(r['power_upper'] for r in rows),'all_evap',max(r['all_evap_upper'] for r in rows),flush=True)
        summary.append(dict(mode=mode,lower=lower,upper=max(r['power_upper'] for r in rows),all_evap_upper=max(r['all_evap_upper'] for r in rows),flow_boxes=len(rows),return_leaves=sum(r['leaves'] for r in rows),all_boxes_physical=all(r['positive_and_A_lt_C'] for r in rows)))
    with open(D/'r3_flow_cover.csv','w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (D/'r3_flow_summary.json').write_text(json.dumps(summary,indent=2));print(summary,flush=True)
if __name__=='__main__':main()
