"""Refine only large exergy ratios; preserve a complete cover."""
from r6_global import *
from r5_exergy import wall_coeff

def main():
 G=np.load(D/'r6_orc_ratios.npy');dg=np.load(D/'r3_frozen_dg.npy');z=np.load(D/'r6_global_cover.npy');out=[]
 for l,u in np.unique(z[:,:2],axis=0):
  zz=z[(z[:,0]==l)&(z[:,1]==u)];mask=zz[:,-1]>.235;out.extend(zz[~mask].tolist());
  if not mask.any():continue
  model,q,theta=wall_coeff(l,u,dg,DUMMY);upper=caps(model,G);tl=np.minimum(1,np.maximum(0,theta[0]));qq=q[0];
  def ewall(x,y):
   tw=add(iv(x),mul(sub(iv(348.15),iv(x)),iv(tl)))[0];f=np.maximum(0,sub(iv(1),div(iv(s.T0),iv(tw)))[0]);el=mul(mean(mul(mul(iv(qq),iv(f)),sub(iv(348.15),iv(y)))),iv(8000.))[0];return max(0,float(el),exlower(model,x,y))
  for _,_,a,b,p,el,ratio in zz[mask]:
   stack=[(a,b,p,ratio)]
   while stack:
    x,y,p,r=stack.pop();v=min(p,upper(x,y));el=ewall(x,y);ratio=min(r,float(hi(v/el))) if el>0 and v>0 else (0 if v<=0 else r)
    if ratio>.235 and y-x>.0390625:
     c=(x+y)/2;stack.extend([(x,c,v,ratio),(c,y,v,ratio)])
    else:out.append([l,u,x,y,v,el,ratio])
 z=np.array(out);np.save(D/'r6_exergy_cover.npy',z);r=dict(leaves=len(z),upper=float(z[:,-1].max()),power_upper=float(z[:,4].max()),scope='positive extraction, wall >= local fluid temperature, frozen R3/R5 model');(D/'r6_exergy.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
if __name__=='__main__':main()
