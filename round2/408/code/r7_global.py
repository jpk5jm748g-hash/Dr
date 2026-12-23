"""Complete inherited R6 power/exergy rectangle cover, new centred EOS and
common-heat affine endpoints. Adaptive flow splitting retains parent bounds."""
from r6_global import *
from r5_exergy import wall_coeff
import os

def make_upper(model,G):
 rq=G[:,2];rd=G[:,3];te=G[:,0];f=s.FAN;A=model.A;ph=model.ph;C=model.C;pw=model.pw;cache={}
 # Since H(x) and C are interval bounded, each cap is a convex, piecewise
 # affine upper function of x (supremum over independent A, ph and C).
 # Evaluate both endpoints; outward interval arithmetic on all coefficients.
 def endpoint(x):
  if x not in cache:
   H=add(mul(A,sub(iv(348.15),iv(x))),ph);H=(H[0][:,None],H[1][:,None]);base=add(pw,iv(s.FIX));v1=sub(mul(sub(iv(rq),iv(f)),H),base)[1];v2=sub(add(mul(sub(iv(rd),iv(f)),H),mul(iv(rd),mul(C,sub(sub(iv(x),iv(s.DTMIN)),iv(te))))),base)[1];idle=sub(mul(iv(-f),H),base)[1][:,0];cache[x]=(v1,v2,idle)
  return cache[x]
 def upper(x,y):
  a,b,i=endpoint(x);c,d,j=endpoint(y);v=np.maximum(np.maximum(i,j),np.max(np.minimum(np.maximum(a,c),np.maximum(b,d)),axis=1));return float(mean(iv(v))[1])
 return upper

def run():
 G=np.load(D/'r7_orc_ratios.npy');dg=np.load(D/'r3_frozen_dg.npy');z=np.load(D/'r6_exergy_cover.npy');out=[];targetp=7150.;targete=.21
 def solve(l,u,zz,depth=0):
  mask=(zz[:,4]>targetp)|(zz[:,-1]>targete)
  if not mask.any():out.extend([[l,u,*row[2:]] for row in zz]);return
  model,q,theta=wall_coeff(l,u,dg,DUMMY);upper=make_upper(model,G);tl=np.minimum(1,np.maximum(0,theta[0]));qq=q[0];new=[]
  for _,_,a,b,p,el,ratio in zz:
   if p>targetp or ratio>targete:
    p=min(p,upper(a,b));tw=add(iv(a),mul(sub(iv(348.15),iv(a)),iv(tl)))[0];f=np.maximum(0,sub(iv(1),div(iv(s.T0),iv(tw)))[0]);E=mul(mean(mul(mul(iv(qq),iv(f)),sub(iv(348.15),iv(b)))),iv(8000.))[0];el=max(el,float(E),exlower(model,a,b),0.);ratio=min(ratio,float(hi(p/el))) if el>0 and p>0 else (0 if p<=0 else ratio)
   new.append([l,u,a,b,p,el,ratio])
  new=np.array(new);bad=(new[:,4]>targetp)|(new[:,-1]>targete)
  # In the low-flow region the inherited residual majorant is broad. Split
  # its flow intervals up to four times, keeping every return leaf.
  maxdepth=4 if l<8 else 2
  if depth<maxdepth and bad.any() and u-l>.006:
   m=(l+u)/2;solve(l,m,new,depth+1);solve(m,u,new,depth+1)
  else:out.extend(new.tolist())
 for j,(l,u) in enumerate(np.unique(z[:,:2],axis=0)):
  solve(float(l),float(u),z[(z[:,0]==l)&(z[:,1]==u)])
  if j%15==0:print('box',j,'leaves',len(out),'p',max(r[4] for r in out),'e',max(r[-1] for r in out),flush=True)
 zz=np.array(out);np.save(D/'r7_cover.npy',zz);lb=json.loads((D/'r5_feasible.json').read_text())['mean_net_lower_W'];lb=max(lb,next((a['lower_W'] for a in json.loads((D/'r7_feasible.json').read_text()) if a['case']=='nominal'),lb)) if (D/'r7_feasible.json').exists() else lb;r=dict(flow_boxes=len(np.unique(zz[:,:2],axis=0)),leaves=len(zz),power_lower_W=lb,power_upper_W=float(max(0,zz[:,4].max())),exergy_upper=float(zz[:,-1].max()),scope='same frozen R3 and R5 continuous EOS class, inherited R6 parent bounds');(D/'r7_global.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
if __name__=='__main__':run()
