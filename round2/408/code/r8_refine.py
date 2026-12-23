"""Second pass: ungrouped EOS ratios, all high-objective cells of first pass.
A separate fixed common-policy search and adverse-scenario upper refinement."""
from r8_global import *
from r7_global import div,mean,sub,add,mul,iv,lo,hi
import csv

def refine():
 z=np.load(D/'r8_cover.npy');c=np.load(D/'r7_orc_cells.npz');G=np.column_stack([c['Tlo'],c['Thi'],div(iv(c['g']),iv(c['qlo']))[1],div(iv(c['g']),iv(c['dlo']))[1]]);dg=np.load(D/'r3_frozen_dg.npy');out=[];count=0;start=time.time()
 for j,(l,u) in enumerate(np.unique(z[:,:2],axis=0)):
  zz=z[(z[:,0]==l)&(z[:,1]==u)];mask=(zz[:,4]>7000)|(zz[:,6]>.195)
  if not mask.any():out.extend(zz.tolist());continue
  model,q,theta=wall_coeff(l,u,dg,DUMMY);upper=make(model,G)
  for row in zz:
   a,b,p,E,rat=row[2:];todo=[(a,b,p,E,rat)]
   while todo:
    a,b,p,E,rat=todo.pop()
    if p>7000 or rat>.195:
     p=min(p,upper(a,b));E=max(E,wall_lower(q,theta,a,b));rat=min(rat,float(hi(p/E))) if E>0 and p>0 else (0. if p<=0 else rat);count+=1
    if (p>7000 or rat>.195) and b-a>.04:
     x=(a+b)/2;todo.extend([(x,b,p,E,rat),(a,x,p,E,rat)])
    else:out.append([l,u,a,b,p,E,rat])
  if j%60==0:print('refine',j,count,time.time()-start,flush=True)
 a=np.array(out);np.save(D/'r8_refined_cover.npy',a);r=dict(power_upper_W=float(a[:,4].max()),exergy_upper=float(a[:,6].max()),leaves=len(a),flow_boxes=len(np.unique(a[:,:2],axis=0)),evaluations=count,evaporation_cells=len(G));(D/'r8_refined.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
 return a,G,dg

def feasible():
 c=np.load(D/'r7_feasible_cycles.npz');dg=np.load(D/'r3_frozen_dg.npy');old=json.loads((D/'r7_feasible.json').read_text());res=[];allrows=[]
 for case,geo,kerr,er,terr in [('nominal',0.,0.,0.,0.),('tight',.005,.001,.0001,.01),('wide',.02,.005,.001,.05)]:
  prior=next(o for o in old if o['case']==case);best=None;params=[(float(lo(v*(1-geo))),float(hi(v*(1+geo)))) for v in s.MODES['combined']] if geo else None
  g=sub(mul(add(iv(s.ETA_G),iv(s.FAN)),mul(tuple(c['wt'].T),(lo(1-er),hi(1+er)))),mul(add(div(iv(1.),iv(s.ETA_M)),iv(s.FAN)),mul(tuple(c['wp'].T),(lo(1-er),hi(1+er)))))[0];assert g.min()>0
  qin=mul(tuple(c['qin'].T),(lo(1-er),hi(1+er)))[1];den=mul(iv(c['denom']),(lo(1-er),hi(1+er)))[1];bt=add(iv(c['bt']),(-terr,terr))[1]
  ms=sorted(set(np.r_[prior['m'],np.arange(max(4,prior['m']-1.5),min(36,prior['m']+1.6),.25)]));xs=sorted(set(np.r_[prior['return_K'],np.arange(prior['return_K']-.65,prior['return_K']+.66,.05)]))
  for m in ms:
   model=FlowModel(float(m),float(m),'combined',dg,DUMMY,params,kerr);assert model.valid
   for x in xs:
    H=add(mul(model.A,sub(iv(348.15),iv(x))),model.ph);th=add(iv(x),div(H,model.C));idle=sub(sub(mul(iv(-s.FAN),H),model.pw),iv(s.FIX));cap1=div((H[0][:,None],H[1][:,None]),iv(qin))[0];num=mul(model.C,sub(sub((th[0][:,None,None],th[1][:,None,None]),iv(s.DTMIN)),iv(bt)));cap2=div(num,iv(den))[0].min(axis=-1);flow=np.maximum(0,np.minimum(cap1,cap2));gains=mul(iv(flow),iv(g))[0];idx=gains.argmax(axis=1);ii=np.arange(len(idx));p=add(idle,iv(gains[ii,idx]))[0];value=float(mean(iv(p))[0]);
    if best is None or value>best[0]:best=(value,float(m),float(x),idx,flow[ii,idx],p)
  value,m,x,idx,flow,p=best;assert value>=prior['lower_W']-1e-6;res.append(dict(case=case,lower_W=value,m=m,return_K=x,cycles=len(c['te']),active_cycles=len(np.unique(idx)),designs=len(ms)*len(xs)));allrows.extend([[case,i,c['te'][j],f,w] for i,(j,f,w) in enumerate(zip(idx,flow,p))]);print(res[-1],flush=True)
 (D/'r8_feasible.json').write_text(json.dumps(res,indent=2));
 with open(D/'r8_schedule.csv','w',newline='') as f:w=csv.writer(f);w.writerow(['case','step','evap_K','orc_kg_s','net_lower_W']);w.writerows(allrows)
 return res

def robust(z,G,dg,f):
 out=[];old=json.loads((D/'r7_robust.json').read_text());rows=[]
 for case,target in [('tight',6940.),('wide',6900.)]:
  prior=next(v for v in old if v['case']==case);mode='r8_adverse_'+case;s.MODES[mode]=tuple(prior['adverse_geometry']);pmax=-np.inf;n=0
  for l,u in np.unique(z[:,:2],axis=0):
   zz=z[(z[:,0]==l)&(z[:,1]==u)];p=np.minimum(zz[:,4],prior['upper_W']);mask=p>target
   if mask.any():
    model=FlowModel(float(l),float(u),mode,dg,DUMMY);upper=make(model,G)
    for i in np.flatnonzero(mask):p[i]=min(p[i],upper(zz[i,2],zz[i,3]));n+=1
   pmax=max(pmax,float(p.max()));rows.extend([[case,l,u,a,b,v] for a,b,v in zip(zz[:,2],zz[:,3],p)])
  lb=next(v['lower_W'] for v in f if v['case']==case);assert lb<=pmax;r=dict(case=case,lower_W=lb,upper_W=pmax,lower_over_upper=lb/pmax,recomputed_leaves=n,total_leaves=len(z));out.append(r);print(r,flush=True)
 (D/'r8_robust.json').write_text(json.dumps(out,indent=2))
 with open(D/'r8_robust_cover.csv','w',newline='') as f:w=csv.writer(f);w.writerow(['case','flow_left','flow_right','return_left','return_right','upper_W']);w.writerows(rows)
if __name__=='__main__':
 f=feasible();z,G,dg=refine();robust(z,G,dg,f)
