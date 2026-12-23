"""Common-return chord envelope, hot-inlet cutoff and concave exergy lower.
Uses R7 frozen primary and archived EOS cells. No physical-site claim."""
import json,time
import numpy as np
from numba import njit
from r7_global import D,DUMMY,s,FlowModel,wall_coeff,iv,lo,hi,add,sub,mul,div,mean
sFIX=s.FIX;sFAN=s.FAN
@njit(cache=True)
def cap_bound(Alo,Ahi,Cl,Cu,pl,pu,pwl,G,x,y):
    total=0.
    for i in range(len(Alo)):
        hx0=Alo[i]*(348.15-x)+pl; hx1=Ahi[i]*(348.15-x)+pu
        hy0=Alo[i]*(348.15-y)+pl; hy1=Ahi[i]*(348.15-y)+pu
        base=pwl+sFIX
        val=max(-sFAN*hx0-base,-sFAN*hy0-base)
        hot=max(x+hx1/Cl,y+hy1/Cl)
        for j in range(len(G)):
            te,rq,rd=G[j,0],G[j,2],G[j,3]
            if hot+1e-8<te+8.: continue
            f=rq-sFAN;g=rd-sFAN
            a=f*(hx1 if f>=0 else hx0)-base
            b=f*(hy1 if f>=0 else hy0)-base
            dx=x-5.-te;dy=y-5.-te
            c=g*(hx1 if g>=0 else hx0)+rd*(Cu if dx>=0 else Cl)*dx-base
            d=g*(hy1 if g>=0 else hy0)+rd*(Cu if dy>=0 else Cl)*dy-base
            a+=1e-4;b+=1e-4;c+=1e-4;d+=1e-4
            u=min(max(a,b),max(c,d));den=(b-a)-(d-c)
            if den!=0.:
                lam=min(1.,max(0.,(c-d)/den))
                u=min(u,max(lam*a+(1-lam)*c,lam*b+(1-lam)*d)+1e-4)
            val=max(val,u)
        total+=val
    return total/len(Alo)+1e-3

def make(model,G):
    Al,Au=model.A;Cl,Cu=map(float,model.C);pl,pu=map(float,model.ph);pw=float(model.pw[0]);Al=np.maximum(0,Al);Au=np.maximum(0,Au);assert np.all(Au>=Al)
    assert max(np.max(Au),Cu,pu,abs(pw))<1e7 and Cl>1e4
    assert np.max(np.abs(G[:,2:]))<1 and np.min(G[:,2:])>=0
    return lambda x,y:cap_bound(Al,Au,Cl,Cu,pl,pu,pw,G,x,y)

def wall_lower(q,theta,x,y):
    ql=np.maximum(0,q[0]);tl=np.maximum(0,np.minimum(1,theta[0]))
    def end(v):
        d=sub(iv(348.15),iv(v));t=add(iv(v),mul(d,iv(tl)))
        f=np.maximum(0,sub(iv(1),div(iv(s.T0),t))[0]);return float(mul(mean(mul(mul(iv(ql),iv(f)),d)),iv(8000.))[0])
    return min(end(x),end(y))

def main():
    z=np.load(D/'r7_cover.npy');G=np.load(D/'r7_orc_ratios.npy');dg=np.load(D/'r3_frozen_dg.npy');out=[];n=0;start=time.time()
    for j,(l,u) in enumerate(np.unique(z[:,:2],axis=0)):
        zz=z[(z[:,0]==l)&(z[:,1]==u)];mask=(zz[:,4]>7050)|(zz[:,6]>.200)
        if not mask.any():out.extend(zz.tolist());continue
        model,q,theta=wall_coeff(l,u,dg,DUMMY);upper=make(model,G)
        for row in zz:
            a,b,p,E,rat=row[2:];todo=[(a,b,p,E,rat)]
            while todo:
                a,b,p,E,rat=todo.pop()
                if p>7050 or rat>.200:
                    p=min(p,upper(a,b));E=max(E,wall_lower(q,theta,a,b));rat=min(rat,float(hi(p/E))) if E>0 and p>0 else (0. if p<=0 else rat);n+=1
                if (p>7050 or rat>.200) and b-a>.08:
                    m=(a+b)/2;todo.extend([(m,b,p,E,rat),(a,m,p,E,rat)])
                else:out.append([l,u,a,b,p,E,rat])
        if j%30==0: print('flow',j,'replays',n,'seconds',time.time()-start,flush=True)
    zz=np.array(out);np.save(D/'r8_cover.npy',zz);old=json.loads((D/'r7_global.json').read_text());r=dict(power_lower_W=old['power_lower_W'],power_upper_W=float(zz[:,4].max()),exergy_upper=float(zz[:,6].max()),flow_boxes=len(np.unique(zz[:,:2],axis=0)),leaves=len(zz),evaluations=n,scope='R7 frozen positive-extraction class and archived continuous EOS groups; inherited numerical assumptions');(D/'r8_global.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
if __name__=='__main__':main()
