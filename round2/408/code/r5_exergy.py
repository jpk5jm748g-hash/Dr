"""Wall-exergy ratio enclosure on the same complete frozen-primary cover.
The ratio upper relaxes control dependencies, but excludes nonpositive heat.
"""
import json
from pathlib import Path
import numpy as np
import study as s
from r3_flow import FlowModel,make_menu
from continuous import iv,lo,hi,add,sub,mul,div,isum,mean
D=Path(__file__).resolve().parent.parent/'data'

def wall_coeff(l,u,dg,menu):
 model=FlowModel(l,u,'combined',dg,menu);q=s.response(2000,(l+u)/2,'combined')[0];ql=np.maximum(0,lo(q-model.err));qu=hi(q+model.err);pref_l=np.cumsum(ql,axis=1)-ql;pref_u=np.cumsum(qu,axis=1)-qu
 # Nonnegative prefix: absolute margin dominates 8 additions (<1e-12).
 pref=(np.maximum(0,lo(pref_l-1e-12)),hi(pref_u+1e-12));theta=add(mul(model.ra,(ql,qu)),mul(model.b,pref));return model,(ql,qu),theta

def main():
 z=np.load(D/'r5_orc_global_cover.npy');flows=np.unique(z[:,:2],axis=0);dg=np.load(D/'r3_frozen_dg.npy');dummy=[dict(qin=1e5,qout=8e4,wt=2e4,wp=10.,denom=np.array([1e5]),bt=np.array([320.]),t3=323.)];out=[]
 for j,(l,u) in enumerate(flows):
  model,q,theta=wall_coeff(l,u,dg,dummy);zz=z[(z[:,0]==l)&(z[:,1]==u)];
  # For positive heat and Twall<=Trock, theta<=1; monotonicity in return.
  # Lower wall temperature uses lower theta, lower return, and Trock fixed.
  tl=np.minimum(1,np.maximum(0,theta[0]));qq=q[0];
  for a,b,x,y,p in zz:
   tw=add(iv(x),mul(sub(iv(348.15),iv(x)),iv(tl)))[0];f=np.maximum(0,sub(iv(1),div(iv(s.T0),iv(tw)))[0]);el=mean(mul(mul(mul(iv(qq),iv(f)),iv(250.)),sub(iv(348.15),iv(y))))[0]*32 # mean over cells and time times 32
   # fallback direct total heat bound and inlet temperature, independent of theta
   E=mul(mul(mean(iv(model.A[0])),sub(iv(348.15),iv(y))),sub(iv(1),div(iv(s.T0),iv(x))))[0];el=max(float(lo(el)),float(E),0.);upper=0. if p<=0 else min(1.,float(hi(p/el))) if el>0 else 1.;out.append([a,b,x,y,p,el,upper])
  if j%50==0:print('exergy boxes',j,'max',max(r[-1] for r in out),flush=True)
 f=json.loads((D/'r5_feasible.json').read_text());m=f['m'];x=f['return_K'];model,q,theta=wall_coeff(m,m,dg,dummy);tw=add(iv(x),mul(sub(iv(348.15),iv(x)),iv(np.minimum(1,theta[1]))))[1];fac=sub(iv(1),div(iv(s.T0),iv(tw)))[1];eu=mul(mean(mul(mul(mul(iv(q[1]),iv(fac)),iv(250.)),sub(iv(348.15),iv(x)))),iv(32))[1];lb=float(lo(f['mean_net_lower_W']/eu));
 np.save(D/'r5_exergy_cover.npy',np.array(out));res=dict(wall_exergy_efficiency_lower=lb,wall_exergy_efficiency_upper=max(r[-1] for r in out),feasible_wall_exergy_upper_W=float(eu),boxes=len(out),scope='frozen primary, continuous EOS cycle class, positive extraction and wall T<=rock');(D/'r5_exergy.json').write_text(json.dumps(res,indent=2));print(res,flush=True)
if __name__=='__main__':main()
