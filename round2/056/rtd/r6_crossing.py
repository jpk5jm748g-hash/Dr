"""Range-split occupation certificate with mandatory crossing costs, exact rational verifier."""
from r5_global import Q,R,C,w,gl,bs,kn,ps,add,mul,sc,bern,shift,scale
from math import lcm
import numpy as np,json
from scipy.optimize import linprog
from pathlib import Path
B=Path(__file__).resolve().parents[1];d=B/'data'
a,b,lo,hi,f0=map(Q,['.16','.25','.13','.32','.1'])
Hs=list(map(Q,['.04','.08','.12','.20','.35','.60']))
raw=[];groups=[]
for j,p in enumerate(ps):
 x=max(lo,kn[j]);y=min(hi,kn[j+1])
 if y<=x:continue
 cuts=sorted(set([x,y]+[t for t in [a,b] if x<t<y]))
 for l,r in zip(cuts,cuts[1:]):
  F=sc(shift(p,l-kn[j],r-l),1000);u=[l,r-l];q=add(u,sc(F,R));assert min(bern(F))>0
  data=list(zip(*[bern(h) for h in [[Q(1)],F,q,u,mul(q,q),mul(q,F),mul(q,u),[Q(int(l>=a and r<=b))]]]))
  raw.extend(data);groups.extend([[l>=a,r<=b]]*len(data))
raw=np.array(raw,dtype=object);groups=np.array(groups)
low=np.array([[int(x*scale//1) for x in row] for row in raw],dtype=object); high=np.array([[-int((-x*scale)//1) for x in row] for row in raw],dtype=object); af=np.array(raw,dtype=float)
def basis(V,g,cross):
 G=g+gl; z=[-V,0,1,0,0,0,0,0];Z=[V*V,0,-V,-V,0,0,1,0];X=[V*V,0,-2*V,0,1,0,0,0]; B0=[0,V,0,0,0,-1,0,0]
 A=[0,V*(1+R*G),0,0,0,0,0,0]; N=[g*x for x in Z]; h0=R*C*C*(1+R*G)
 Ws=[[B0[i]-G*X[i]-h0*w*w*(2*t*Z[i]-t*t*X[i]) for i in range(8)] for t in bs]
 if cross:
  for H in Hs:
   T=[4*f0*H*(b-a),0,0,0,0,0,0,-H*H]
   Ws.append([B0[i]-G*X[i]-h0*T[i] for i in range(8)])
 return np.array([[Q(x) for x in row] for row in [A,*[[-x for x in row] for row in Ws],[-x for x in z]]],dtype=object),np.array(list(map(Q,N)),dtype=object)
def tensors(v0,v1,g0,g1,cross):
 vm=(v0+v1)/2
 for g in [g0,g1]:
  A,N=basis(v0,g,cross);M,K=basis(vm,g,cross);B,P=basis(v1,g,cross)
  yield A,N;yield 2*M-(A+B)/2,2*K-(N+P)/2;yield B,P

def mask(case):return groups[:,0] if case=='min_ge_a' else groups[:,1] if case=='max_le_b' else np.ones(len(raw),bool)
def verify(weights,tt,msk):
 mins=[]
 for A,N in tt:
  q=np.array(weights,dtype=object)@A-N;den=lcm(*(Q(x).denominator for x in q)); nums=np.array([int(Q(x)*den) for x in q],dtype=object)
  val=np.where(nums>=0,low[msk],high[msk])@nums;mins.append(Q(int(min(val)),den*scale))
 return min(mins)
def solve(v0,v1,g0,g1,case,old):
 tt=list(tensors(v0,v1,g0,g1,case=='cross'));msk=mask(case);af0=af[msk];As=[];Ns=[]
 for A,N in tt:As.append(af0@np.array(A,float).T);Ns.append(af0@np.array(N,float))
 n=As[0].shape[1];res=linprog([1]+[0]*(n-1),A_ub=-np.vstack(As),b_ub=-np.concatenate(Ns),bounds=[(0,1)]+[(0,None)]*(n-2)+[(None,None)],method='highs')
 rr={'case':case,'eta_exact':str(old),'method':'inherited'}
 if res.success:
  tail=[Q(str(float(x))) for x in res.x[1:]]
  for slack in [.000001,.00001,.0001,.001]:
   eta=Q(str(float(res.x[0]+slack)))
   if eta>=old:break
   weights=[eta,*tail];m=verify(weights,tt,msk)
   if m>=0:rr.update(eta_exact=str(eta),method='R6 crossing',weights_exact=list(map(str,weights)),minimum_exact=str(m));break
 return rr
def calc_leaf(r):
 v0,v1=map(Q,r['Vs']);g0,g1=map(Q,r['Gr_mS']);old=Q(r['eta_exact']);return [solve(v0,v1,g0,g1,k,old) for k in ['min_ge_a','max_le_b','cross']]
if __name__=='__main__':
 x=json.load(open(d/'r5_global.json'));leaves=[r for p in x['rows'] for r in p['children'] or [p['parent']]];out=[]
 for r in leaves:
  old=Q(r['eta_exact']);cases=calc_leaf(r) if old>Q('.17') else []
  top=max([Q(t['eta_exact']) for t in cases] or [old]);out.append(dict(Vs=r['Vs'],Gr_mS=r['Gr_mS'],prior=r['eta_exact'],cases=cases,upper_exact=str(top)))
  print(len(out),float(old),float(top),[round(float(Q(t['eta_exact'])),6) for t in cases],flush=True)
  json.dump(dict(a=str(a),b=str(b),rows=out,complete=len(out)==len(leaves),upper_exact=str(max(Q(t['upper_exact']) for t in out))),open(d/'r6_crossing.json','w'),indent=2)
