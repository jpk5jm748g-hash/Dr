"""Exact rational replay of piecewise weighted mandatory-traversal inequalities.
LP proposes multipliers only. Parent R6 coverage and non-cross cases unchanged.
"""
from r5_global import Q,R,C,w,gl,bs,kn,ps,add,mul,sc,bern,shift,scale
from math import lcm
import numpy as np,json,sys
from scipy.optimize import linprog
from pathlib import Path
import os
D=Path(__file__).resolve().parents[1]/'data'; _base=list(map(Q,['.16','.1825','.205','.2275','.25']))
# Round-2 GHA change: NBINS (multiple of 4) refines each R7 bin into NBINS/4 equal rational sub-bins of [0.16,0.25].
# The R7 weighted traversal theorem holds for any nonnegative piecewise-constant H supported in [a,b], so any finer
# rational partition is admissible. NBINS=4 (default) reproduces R7/R8/I exactly.
_m=int(os.environ.get('NBINS','4'))//4; assert _m>=1 and int(os.environ.get('NBINS','4'))%4==0
edges=[_base[i]+(_base[i+1]-_base[i])*Q(k,_m) for i in range(4) for k in range(_m)]+[_base[-1]]
ds=np.diff(edges);nb=len(ds); f0=Q('.1')
raw=[]
for j,p in enumerate(ps):
 x=max(Q('.13'),kn[j]);y=min(Q('.32'),kn[j+1]);
 if y<=x:continue
 cuts=sorted(set([x,y]+[t for t in edges if x<t<y]))
 for l,r in zip(cuts,cuts[1:]):
  F=sc(shift(p,l-kn[j],r-l),1000);u=[l,r-l];q=add(u,sc(F,R));assert min(bern(F))>0
  raw.extend(zip(*[bern(h) for h in [[Q(1)],F,q,u,mul(q,q),mul(q,F),mul(q,u)]+[[Q(int(l>=a and r<=b))] for a,b in zip(edges[:-1],edges[1:])]]))
raw=np.array(raw,dtype=object);af=np.array(raw,float);low=np.array([[int(x*scale//1) for x in row] for row in raw],dtype=object);high=np.array([[-int((-x*scale)//1) for x in row] for row in raw],dtype=object)
def basis(V,g,profiles):
 G=g+gl; z=[-V,0,1,0,0,0,0];Z=[V*V,0,-V,-V,0,0,1];X=[V*V,0,-2*V,0,1,0,0];B0=[0,V,0,0,0,-1,0];A=[0,V*(1+R*G),0,0,0,0,0];N=[g*x for x in Z];h0=R*C*C*(1+R*G)
 pad=lambda x:list(x)+[Q(0)]*nb
 A,N,z,Z,X,B0=map(pad,[A,N,z,Z,X,B0]);Ws=[[B0[i]-G*X[i]-h0*w*w*(2*t*Z[i]-t*t*X[i]) for i in range(7+nb)] for t in bs]
 for H in profiles:
  T=[4*f0*sum(h*d for h,d in zip(H,ds)),0,0,0,0,0,0]+[-h*h for h in H]
  Ws.append([B0[i]-G*X[i]-h0*T[i] for i in range(7+nb)])
 return np.array([[Q(x) for x in row] for row in [A,*[[-x for x in row] for row in Ws],[-x for x in z]]],dtype=object),np.array(list(map(Q,N)),dtype=object)
def tensors(v0,v1,g0,g1,profiles):
 vm=(v0+v1)/2
 for g in [g0,g1]:
  A,N=basis(v0,g,profiles);M,K=basis(vm,g,profiles);B,P=basis(v1,g,profiles)
  yield A,N;yield 2*M-(A+B)/2,2*K-(N+P)/2;yield B,P
def verify(weights,tt):
 assert min(weights[1:-1])>=0 and weights[0]>=0
 vals=[]
 for A,N in tt:
  q=np.array(weights,dtype=object)@A-N;den=lcm(*(Q(x).denominator for x in q));nums=np.array([int(Q(x)*den) for x in q],dtype=object)
  val=np.where(nums>=0,low,high)@nums;vals.append(Q(int(min(val)),den*scale))
 return min(vals)
def solve(r):
 old=Q(r['upper_exact']);v0,v1=map(Q,r['Vs']);g0,g1=map(Q,r['Gr_mS']);cases={x['case']:Q(x['eta_exact']) for x in r['cases']}
 out={'Vs':r['Vs'],'Gr_mS':r['Gr_mS'],'prior':str(old),'upper_exact':str(old),'method':'R6 inherited'}
 if not cases or old<=Q('.20') or cases['cross']<old:return out
 oldcross=cases['cross'];profiles=[[Q(h)]*nb for h in ['.04','.08','.12','.20','.35','.60']];best=None
 for step in range(int(os.environ.get('R7STEPS','12'))):  # R7: 12 profile-generation rounds; GHA may raise it
  tt=list(tensors(v0,v1,g0,g1,profiles));As=[];Ns=[]
  for A,N in tt:As.append(af@np.array(A,float).T);Ns.append(af@np.array(N,float))
  n=As[0].shape[1];res=linprog([1]+[0]*(n-1),A_ub=-np.vstack(As),b_ub=-np.concatenate(Ns),bounds=[(0,1)]+[(0,None)]*(n-2)+[(None,None)],method='highs')
  if not res.success:break
  best=(res,tt,[list(h) for h in profiles]);dual=-res.ineqlin.marginals.reshape(6,len(raw));G=np.repeat([float(g0+gl),float(g1+gl)],3);h0=float(R*C*C)*(1+float(R)*G);z=(dual*h0[:,None]).sum(axis=0);mass=z@af[:,7:];tot=z@af[:,0]
  H=[Q(str(round(float(np.clip(2*float(f0*d)*tot/max(1e-16,m),.005,4.)),6))) for d,m in zip(ds,mass)]
  if H in profiles:break
  profiles.append(H)
 if best:
  res,tt,profiles=best;tail=list(map(lambda x:Q(str(float(x))),res.x[1:]));tail[:-1]=[max(Q(0),x) for x in tail[:-1]]
  for slack in [.000002,.00001,.0001,.001]:
   eta=Q(str(float(res.x[0]+slack)));top=max(eta,cases['min_ge_a'],cases['max_le_b'])
   if top>=old:break
   m=verify([eta,*tail],tt)
   if m>=0:
    out.update(method='R7 weighted',upper_exact=str(top),cross_exact=str(eta),profiles=[list(map(str,h)) for h in profiles],weights_exact=list(map(str,[eta,*tail])),minimum_exact=str(m));break
 return out
if __name__=='__main__':
 prior=json.load(open(D/'r6_crossing.json'))['rows'];out=[]
 for r in prior:
  rr=solve(r);out.append(rr);print(len(out),float(Q(rr['prior'])),float(Q(rr['upper_exact'])),rr['method'],flush=True)
  json.dump(dict(rows=out,complete=len(out)==len(prior),upper_exact=str(max(Q(t['upper_exact']) for t in out)),edges=list(map(str,edges))),open(D/'r7_cross.json','w'),indent=2)
