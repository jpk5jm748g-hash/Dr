"""Local residual wall envelope, refined nominal cover and adverse kernel scenarios.
Uses archived interval coefficients and R3 arithmetic assumptions. No new field model.
Every leaf inherits its previously valid upper bounds."""
import json,csv,time
import numpy as np
from types import SimpleNamespace
from r8_global import *
from r3_flow import hydraulic,majorant
from continuous import isum

def coefficients(l,u,dg,mode='combined',nominal=True):
 m=(l+u)/2;r,_,ph,pw,*_=s.hydraulics(2000,m,mode);b=250/(m/4*s.CP);ra=b/-np.expm1(-b/r)
 if nominal:q=s.response(2000,m,mode)[0]
 else:
  block=np.eye(4)*ra+dg[0];mat=np.kron(np.eye(8),block)+np.kron(np.tril(np.ones((8,8)),-1),b*np.eye(4));inv=np.linalg.inv(mat);q=np.zeros((120,8,4));ones=np.ones(32)
  for i in range(120):
   hist=np.einsum('ijk,ilk->lj',dg[1:i+1][::-1],q[:i]) if i else np.zeros((8,4));q[i]=(inv@(ones-hist.ravel())).reshape(8,4)
 R,B,PH,PW=hydraulic(l,u,mode);C=mul((l,u),iv(s.CP));v=np.max(abs(q),axis=2);prefix=np.cumsum(v,axis=1)-v
 qr=ra*q+b*(np.cumsum(q,axis=1)-q)
 for i in range(120):qr[i]+=np.einsum('ijk,ilk->lj',dg[:i+1][::-1],q[:i+1])
 abs_sum=(abs(ra)+8*abs(b)+np.sum(np.max(np.sum(abs(dg),axis=2),axis=1)))*float(v.max());assert abs_sum<1000 and np.max(abs(qr-1))<1e-9
 da=max(abs(R[0]-ra),abs(R[1]-ra));db=max(abs(B[0]-b),abs(B[1]-b));eps=hi((1e-8+hi(da)*v+hi(db)*prefix)*(1+1e-12));d0=isum(iv(dg),axis=2)[1].max(axis=1);off=dg[0].copy();np.fill_diagonal(off,0.);beta=float(np.min(sub(add(iv(R[0]),iv(np.diag(dg[0]))),isum(iv(off),axis=1))[0]));assert beta>0
 e=majorant(eps,B[1],d0,beta);aa=mul(isum(iv(q.reshape(120,-1)),axis=1),iv(250.));err=mul(isum(iv(e),axis=1),iv(1000.))[1];A=sub(aa,iv(err))[0],add(aa,iv(err))[1];model=SimpleNamespace(A=A,C=C,ph=PH,pw=PW,ra=R,b=B)
 ql=np.maximum(0,sub(iv(q),iv(e[:,:,None]))[0]);qu=add(iv(q),iv(e[:,:,None]))[1];assert np.all(qu>=ql)
 # For positive-extraction class, use local (not maximum-over-all-cells) error.
 # Prefix over upstream axial cells with no subtractive cancellation.
 pref_l=np.zeros_like(ql);pref_u=np.zeros_like(qu)
 for j in range(1,8):pref_l[:,j]=isum(iv(ql[:,:j]),axis=1)[0];pref_u[:,j]=isum(iv(qu[:,:j]),axis=1)[1]
 theta=add(mul(R,(ql,qu)),mul(B,(np.maximum(0,pref_l),pref_u)));return model,(ql,qu),theta

def main():
 z=np.load(D/'r8_refined_cover.npy');c=np.load(D/'r7_orc_cells.npz');G=np.column_stack([c['Tlo'],c['Thi'],div(iv(c['g']),iv(c['qlo']))[1],div(iv(c['g']),iv(c['dlo']))[1]]);dg=np.load(D/'r3_frozen_dg.npy');assert np.min(dg)>=0
 out=[];n=0;start=time.time()
 # Re-evaluate material leaves, retain all others. Local residual reduces
 # exergy dependency; further return subdivision reduces common-x relaxation.
 for j,(l,u) in enumerate(np.unique(z[:,:2],axis=0)):
  zz=z[(z[:,0]==l)&(z[:,1]==u)];mask=(zz[:,4]>6975)|(zz[:,6]>.19)
  if not mask.any():out.extend(zz.tolist());continue
  model,q,theta=coefficients(l,u,dg);upper=make(model,G)
  for row in zz:
   a,b,p,E,rat=row[2:];todo=[(a,b,p,E,rat)]
   while todo:
    a,b,p,E,rat=todo.pop()
    if p>6975 or rat>.19:
     p=min(p,upper(a,b));E=max(E,wall_lower(q,theta,a,b));rat=min(rat,float(hi(p/E))) if E>0 and p>0 else (0. if p<=0 else rat);n+=1
    if (p>6975 or rat>.193) and b-a>.019531251:
     x=(a+b)/2;todo.extend([(x,b,p,E,rat),(a,x,p,E,rat)])
    else:out.append([l,u,a,b,p,E,rat])
  if j%70==0:print('nominal flow',j,'evaluations',n,'seconds',time.time()-start,flush=True)
 a=np.array(out);np.save(D/'r9_cover.npy',a);res=dict(power_upper_W=float(a[:,4].max()),exergy_upper=float(a[:,6].max()),leaves=len(a),flow_boxes=len(np.unique(a[:,:2],axis=0)),evaluations=n);(D/'r9_global.json').write_text(json.dumps(res,indent=2));print(res,flush=True)
 # Each scaled frozen kernel and adverse geometry is an explicit member of the
 # inherited independent coefficient box, with nominal stable EOS.
 out=[];old=json.loads((D/'r7_robust.json').read_text());old8=json.loads((D/'r8_robust.json').read_text());rows=[]
 for case,kerr,target in [('tight',.001,6920.),('wide',.005,6860.)]:
  prior=next(v for v in old if v['case']==case);prior8=next(v for v in old8 if v['case']==case);mode='r9_adverse_'+case;s.MODES[mode]=tuple(prior['adverse_geometry']);adg=dg*(1+.99*kerr);pmax=-np.inf;nn=0
  # Check exact rounded arrays remain within allowed relative tolerance.
  assert np.all(adg>=dg) and np.all(adg<=dg*(1+kerr))
  for l,u in np.unique(a[:,:2],axis=0):
   zz=a[(a[:,0]==l)&(a[:,1]==u)];p=np.minimum(zz[:,4],prior8['upper_W']);mask=p>target
   if mask.any():
    mod,_,_=coefficients(l,u,adg,mode,False);upper=make(mod,G)
    for i in np.flatnonzero(mask):p[i]=min(p[i],upper(zz[i,2],zz[i,3]));nn+=1
   pmax=max(pmax,float(p.max()));rows.extend([[case,l,u,x,y,v] for x,y,v in zip(zz[:,2],zz[:,3],p)])
  r=dict(case=case,upper_W=pmax,kernel_multiplier=1+.99*kerr,geometry=list(s.MODES[mode]),recomputed_leaves=nn,total_leaves=len(a));out.append(r);print(r,flush=True)
 (D/'r9_robust.json').write_text(json.dumps(out,indent=2));
 with open(D/'r9_robust_cover.csv','w',newline='') as f:w=csv.writer(f);w.writerow(['case','flow_left','flow_right','return_left','return_right','upper_W']);w.writerows(rows)
if __name__=='__main__':main()
