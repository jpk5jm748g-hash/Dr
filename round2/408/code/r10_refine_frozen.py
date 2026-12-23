"""One independent targeted refinement of the old frozen R9 cover. NOT the R10 plant optimum."""
import json, time
from r9_global import *

def main():
 z=np.load(D/'r9_cover.npy');c=np.load(D/'r7_orc_cells.npz');G=np.column_stack([c['Tlo'],c['Thi'],div(iv(c['g']),iv(c['qlo']))[1],div(iv(c['g']),iv(c['dlo']))[1]]);dg=np.load(D/'r3_frozen_dg.npy');out=[];parents=[];count=0;t=time.time();cache={}
 mask=(z[:,4]>6985)|(z[:,6]>.1945)
 for i,row in enumerate(z):
  l,u,a,b,p,E,rat=map(float,row)
  if not mask[i]:out.append(row);parents.append(i);continue
  m=(l+u)/2;x=(a+b)/2
  for ll,uu in [(l,m),(m,u)]:
   key=(ll,uu)
   if key not in cache:
    mod,q,tth=coefficients(ll,uu,dg);cache[key]=(make(mod,G),q,tth)
   upper,q,tth=cache[key]
   for aa,bb in [(a,x),(x,b)]:
    up=min(p,upper(aa,bb));el=max(E,wall_lower(q,tth,aa,bb));ra=min(rat,float(hi(up/el))) if el>0 and up>0 else (0. if up<=0 else rat);out.append([ll,uu,aa,bb,up,el,ra]);parents.append(i);count+=1
  if count%1000==0:print('refined',count,'elapsed',time.time()-t,flush=True)
 out=np.asarray(out);parents=np.asarray(parents);assert len(out)==len(z)+3*mask.sum();assert np.array_equal(np.bincount(parents),1+3*mask);assert np.all(out[:,4]<=z[parents,4]) and np.all(out[:,6]<=z[parents,6]);
 np.savez_compressed(D/'r10_frozen_cover.npz',cover=out,parent=parents);r=dict(scope='old R9 frozen positive-extraction model only; inherited interval and floating point assumptions',old_power_upper_W=float(z[:,4].max()),power_upper_W=float(out[:,4].max()),old_exergy_upper=float(z[:,6].max()),exergy_upper=float(out[:,6].max()),leaves=len(out),subdivided_parents=int(mask.sum()),new_evaluations=count);(D/'r10_frozen_refinement.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
if __name__=='__main__':main()
