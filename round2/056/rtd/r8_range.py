"""Range-resolved dual, exact rational replay. All unrefined boxes inherit R7."""
from r5_global import Q,R,C,w,gl,kn,ps,add,mul,sc,bern,shift,scale
import numpy as np,json,sys
from pathlib import Path
from math import lcm
from scipy.optimize import linprog
D=Path(__file__).resolve().parents[1]/'data'; edges=list(map(Q,['.13','.16','.20','.24','.28','.32'])); n=len(edges)-1; widths=np.diff(edges)
raw=[];groups=[]
for j,p in enumerate(ps):
 l=max(edges[0],kn[j]);r=min(edges[-1],kn[j+1])
 if r<=l:continue
 cuts=sorted(set([l,r]+[x for x in edges if l<x<r]))
 for a,b in zip(cuts,cuts[1:]):
  i=next(i for i in range(n) if edges[i]<=a<b<=edges[i+1]);F=sc(shift(p,a-kn[j],b-a),1000);u=[a,b-a];q=add(u,sc(F,R));assert min(bern(F))>0
  raw.extend(zip(*[bern(h) for h in [[Q(1)],F,q,u,mul(q,q),mul(q,F),mul(q,u)]+[[Q(int(k==i))] for k in range(n)]]));groups.extend([i]*7)
raw=np.array(raw,object);groups=np.array(groups);af=np.array(raw,float);low=np.array([[int(x*scale//1) for x in row] for row in raw],object);high=np.array([[-int((-x*scale)//1) for x in row] for row in raw],object)
bs=list(map(Q,['.8','1','1.2','1.4','1.6','1.8']))
def basis(V,g,Hs):
 G=g+gl;z=[-V,0,1,0,0,0,0];Z=[V*V,0,-V,-V,0,0,1];X=[V*V,0,-2*V,0,1,0,0];B=[0,V,0,0,0,-1,0];A=[0,V*(1+R*G),0,0,0,0,0];N=[g*x for x in Z];h=R*C*C*(1+R*G)
 A,N,z,Z,X,B=[list(x)+[Q(0)]*n for x in [A,N,z,Z,X,B]]
 Ws=[[B[i]-G*X[i]-h*w*w*(2*t*Z[i]-t*t*X[i]) for i in range(7+n)] for t in bs]
 for H in Hs:
  T=[Q(2,5)*sum(x*d for x,d in zip(H,widths)),0,0,0,0,0,0]+[-x*x for x in H];Ws.append([B[i]-G*X[i]-h*T[i] for i in range(7+n)])
 return np.array([A,*[[-x for x in v] for v in Ws],[-x for x in z]],object),np.array(N,object)
def tensors(v0,v1,g0,g1,H):
 for g in [g0,g1]:
  A,N=basis(v0,g,H);M,K=basis((v0+v1)/2,g,H);B,P=basis(v1,g,H);yield A,N;yield 2*M-(A+B)/2,2*K-(N+P)/2;yield B,P
def verify(wt,tt,mask):
 assert min(wt[:-1])>=0;vals=[]
 for A,N in tt:
  q=np.array(wt,object)@A-N;den=lcm(*(Q(x).denominator for x in q));nums=np.array([int(Q(x)*den) for x in q],object);vals.append(Q(int(min(np.where(nums>=0,low[mask],high[mask])@nums)),den*scale))
 return min(vals)
def solve(r,i,j):
 prior=Q(r['upper_exact']);v0,v1=map(Q,r['Vs']);g0,g1=map(Q,r['Gr_mS']);mask=(groups>=i)&(groups<=j);a=af[mask];H=[]
 if j>i+1:H=[[Q(h) if i<k<j else Q(0) for k in range(n)] for h in ['.04','.08','.16','.32','.64']]
 best=None
 for step in range(4 if H else 1):
  tt=list(tensors(v0,v1,g0,g1,H));AA=np.vstack([a@np.array(A,float).T for A,N in tt]);NN=np.concatenate([a@np.array(N,float) for A,N in tt]);m=AA.shape[1]
  sol=linprog([1]+[0]*(m-1),A_ub=-AA,b_ub=-NN,bounds=[(0,1)]+[(0,None)]*(m-2)+[(None,None)],method='highs')
  if not sol.success:break
  best=(sol,tt,[list(h) for h in H]);
  if not H:break
  dual=-sol.ineqlin.marginals.reshape(6,len(a));G=np.repeat([float(g0+gl),float(g1+gl)],3);z=(dual*(float(R*C*C)*(1+float(R)*G))[:,None]).sum(axis=0);mass=z@a[:,7:];tot=z@a[:,0]
  h=[Q(str(round(float(np.clip(.2*float(widths[k])*tot/max(1e-16,mass[k]),.002,4)),6))) if i<k<j else Q(0) for k in range(n)]
  if h in H:break
  H.append(h)
 out=dict(i=i,j=j,upper_exact=str(prior),method='inherited')
 if best:
  sol,tt,H=best;tail=[Q(str(float(x))) for x in sol.x[1:]];tail[:-1]=[max(Q(0),x) for x in tail[:-1]]
  for slack in [.000002,.00002,.0002,.001]:
   eta=Q(str(float(sol.x[0]+slack)))
   if eta>=prior:break
   wt=[eta,*tail];m=verify(wt,tt,mask)
   if m>=0:out.update(upper_exact=str(eta),method='range',profiles=[list(map(str,h)) for h in H],weights=list(map(str,wt)),minimum=str(m));break
 return out

def replay(x,prior):
 assert x['edges']==list(map(str,edges));seen=set();bounds=[Q(r['upper_exact']) for r in prior];count=0
 for group in x['groups']:
  k=group['index'];assert k not in seen;seen.add(k);r=prior[k];assert group['Vs']==r['Vs'] and group['Gr_mS']==r['Gr_mS'];cases=group['cases'];assert {(c['i'],c['j']) for c in cases}=={(i,j) for i in range(n) for j in range(i,n)} and len(cases)==n*(n+1)//2
  v0,v1=map(Q,r['Vs']);g0,g1=map(Q,r['Gr_mS']);vs=[]
  for c in cases:
   i,j=c['i'],c['j'];eta=Q(c['upper_exact']);assert eta<=bounds[k]
   if c['method']=='inherited':assert eta==bounds[k]
   else:
    assert c['method']=='range';H=[list(map(Q,h)) for h in c['profiles']];assert all(len(h)==n and min(h)>=0 and all(h[k]==0 for k in range(n) if not i<k<j) for h in H);wt=list(map(Q,c['weights']));assert wt[0]==eta and len(wt)==len(bs)+len(H)+2;v=verify(wt,list(tensors(v0,v1,g0,g1,H)),(groups>=i)&(groups<=j));assert v>=0 and v==Q(c['minimum']);count+=1
   vs.append(eta)
  bounds[k]=max(vs);assert bounds[k]==Q(group['upper_exact'])
 assert max(bounds)==Q(x['upper_exact']);return dict(new_certificates=count,refined_boxes=len(seen),total_parent_boxes=len(prior),upper_exact=str(max(bounds)),upper_percent=float(100*max(bounds)))
if __name__=='__main__':
 prior=json.load(open(D/'r7_cross.json'))['rows'];out=[];bounds=[Q(r['upper_exact']) for r in prior];file=D/'r8_range.json'
 if '--replay' in sys.argv:
  z=replay(json.load(open(file)),prior);json.dump(z,open(D/'r8_range_replay.json','w'),indent=2);print(z);sys.exit()
 for k in sorted(range(len(prior)),key=lambda k:bounds[k],reverse=True)[:int(sys.argv[1]) if len(sys.argv)>1 else 24]:
  r=prior[k];cases=[solve(r,i,j) for i in range(n) for j in range(i,n)];old=bounds[k];bounds[k]=max(Q(c['upper_exact']) for c in cases);out.append(dict(index=k,Vs=r['Vs'],Gr_mS=r['Gr_mS'],cases=cases,upper_exact=str(bounds[k])));x=dict(edges=list(map(str,edges)),groups=out,upper_exact=str(max(bounds)));file.write_text(json.dumps(x,indent=2));print(k,float(old),float(bounds[k]),float(max(bounds)),flush=True)
