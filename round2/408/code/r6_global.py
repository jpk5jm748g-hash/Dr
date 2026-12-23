"""Replay all primary flow boxes, using improved EOS ratios and a common
heat variable in the affine caps. Frozen model, not a physical-wall certificate."""
import csv,json
import numpy as np
import study as s
from r3_flow import FlowModel
from continuous import iv,lo,hi,add,sub,mul,div,mean
from pathlib import Path
D=Path(__file__).resolve().parent.parent/'data'
DUMMY=[dict(qin=1e5,qout=8e4,wt=2e4,wp=10.,denom=np.array([1e5]),bt=np.array([320.]),t3=323.)]

def caps(model,G):
 A=(model.A[0][:,None],model.A[1][:,None]);C=model.C;ph=model.ph;pw=model.pw
 rq=iv(G[:,2]);rd=iv(G[:,3]);hf=sub(rq,iv(s.FAN));hd=sub(rd,iv(s.FAN));a1=mul(hf,A);b1=sub(sub(mul(hf,ph),pw),iv(s.FIX));a2=sub(mul(hd,A),mul(rd,C));b2=sub(sub(add(mul(hd,ph),mul(mul(rd,C),sub(sub(iv(348.15),iv(s.DTMIN)),iv(G[:,0])))),pw),iv(s.FIX));ia=mul(iv(-s.FAN),A);ib=sub(sub(mul(iv(-s.FAN),ph),pw),iv(s.FIX))
 # All endpoints evaluated with outward rounding; affine line upper bound for entire box.
 def upper(x,y):
  d=(sub(iv(348.15),iv(y))[0],sub(iv(348.15),iv(x))[1]);v1=add(mul(a1,d),b1)[1];v2=add(mul(a2,d),b2)[1];idle=add(mul(ia,d),ib)[1];v=np.maximum(idle[:,0],np.max(np.minimum(v1,v2),axis=1));return float(mean(iv(v))[1])
 return upper

def exlower(model,x,y):
 # For feasible states, heat positivity and wall >= fluid. Exact fluid exergy
 # integral, bounded from below with 16 positive left rectangles.
 Q=mul(iv(np.maximum(0,model.A[0])),sub(iv(348.15),iv(y)))[0];Q=np.maximum(0,Q)
 f=iv(np.zeros_like(Q));C=iv(model.C[1]);T=iv(x)
 for j in range(16):
  t=add(T,div(mul(iv(Q),iv(j/16)),C));fac=np.maximum(0,sub(iv(1),div(iv(s.T0),t))[0]);f=add(f,iv(fac))
 return max(0,float(mean(mul(iv(Q),div(f,iv(16))))[0]))

def main():
 G=np.load(D/'r6_orc_ratios.npy');dg=np.load(D/'r3_frozen_dg.npy');prior=np.load(D/'r5_orc_global_cover.npy');out=[];old_ex=.523845
 for j,(l,u) in enumerate(np.unique(prior[:,:2],axis=0)):
  model=FlowModel(l,u,'combined',dg,DUMMY);upper=caps(model,G);zz=prior[(prior[:,0]==l)&(prior[:,1]==u)];
  for _,_,a,b,old in zz:
   stack=[(a,b,old)]
   while stack:
    x,y,old=stack.pop();v=min(old,upper(x,y));ex=exlower(model,x,y);ratio=min(old_ex,float(hi(v/ex))) if ex>0 and v>0 else (0 if v<=0 else old_ex)
    # Finer return partition only for material upper powers.
    if v>7250 and y-x>.0390625:
     c=(x+y)/2;stack.extend([(x,c,v),(c,y,v)])
    else:out.append([l,u,x,y,v,ex,ratio])
  if j%20==0:print('flow',j,'leaves',len(out),'max',max(v[4] for v in out),'ex',max(v[-1] for v in out),flush=True)
 z=np.array(out);np.save(D/'r6_global_cover.npy',z);f=json.loads((D/'r5_feasible.json').read_text());lb=f['mean_net_lower_W'];ub=float(z[:,4].max());r=dict(flow_boxes=len(np.unique(z[:,:2],axis=0)),return_leaves=len(z),global_lower_W=lb,global_upper_W=ub,gap_W=ub-lb,lower_over_upper=lb/ub,exergy_upper=float(z[:,-1].max()),scope='R3 frozen positive-load primary model and R5 EOS domain; same cycle class')
 (D/'r6_global.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
if __name__=='__main__':main()
