"""Exact tensor Bernstein dual of a stronger occupation-measure relaxation.
LP is only a proposal. Integer rounding of each exact rational primitive
Bernstein coefficient, followed by exact integer dot products, proves all signs.
Units V, mA, mS, ps, fF, kOhm. See R5 manuscript.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from fractions import Fraction as Q
from math import comb, lcm
import numpy as np,json
from pathlib import Path
from scipy.optimize import linprog
B=Path(__file__).resolve().parents[1]; d=B/'data'; S=json.load(open(d/'r3_spline_exact.json'));kn=list(map(Q,S['knots_V']));ps=[list(map(Q,a)) for a in S['stitched_coefficients_A']]
R=Q(1,200); C=Q(json.load(open(d/'r2_refine.json'))['best']['efficiency']['C_fF']); w=Q('0.6283185307179586'); gl=Q('1.5'); bs=[Q(1),Q('1.2'),Q('1.4')];
# Rational lower frequency, from Machin formula.
def at(x,n):return sum((-1)**j*x**(2*j+1)/Q(2*j+1) for j in range(n))
assert w < (16*at(Q(1,5),14)-4*at(Q(1,239),9))/5

def add(a,b):return [(a[i] if i<len(a) else Q(0))+(b[i] if i<len(b) else Q(0)) for i in range(max(len(a),len(b)))]
def mul(a,b):return [sum(a[i]*b[k-i] for i in range(len(a)) if 0<=k-i<len(b)) for k in range(len(a)+len(b)-1)]
def sc(a,k):return [k*x for x in a]
def bern(a,n=6):
 a=a+[Q(0)]*(n+1-len(a));return [sum(a[j]*Q(comb(k,j),comb(n,j)) for j in range(k+1)) for k in range(n+1)]
def shift(a,x,h):return [sum(a[k]*comb(k,j)*x**(k-j)*h**j for k in range(j,len(a))) for j in range(len(a))]
raw=[]
for j,p in enumerate(ps):
 a=max(Q('.13'),kn[j]);b=min(Q('.32'),kn[j+1]);
 if b<=a:continue
 F=sc(shift(p,a-kn[j],b-a),1000);u=[a,b-a];q=add(u,sc(F,R));assert min(bern(F))>0
 raw.extend(zip(*[bern(h) for h in [[Q(1)],F,q,u,mul(q,q),mul(q,F),mul(q,u)]]))
scale=10**15
low=np.array([[int(x*scale//1) for x in row] for row in raw],dtype=object); high=np.array([[-int((-x*scale)//1) for x in row] for row in raw],dtype=object); af=np.array(raw,dtype=float)
# residual eta * (1+RG) V F - Gr Z - sum mu_i W_i - lambda z.
def basis(V,g):
 G=g+gl; z=[-V,0,1,0,0,0,0]; Z=[V*V,0,-V,-V,0,0,1]; X=[V*V,0,-2*V,0,1,0,0]; B0=[0,V,0,0,0,-1,0];
 A=[0,V*(1+R*G),0,0,0,0,0]; N=[g*x for x in Z]; h=R*C*C*(1+R*G)*w*w
 W=[[B0[i]-G*X[i]-h*(2*b*Z[i]-b*b*X[i]) for i in range(7)] for b in bs]
 return np.array([A,*[[-x for x in a] for a in W],[-x for x in z]],dtype=object),np.array(N,dtype=object)
def tensor(v0,v1,g0,g1):
 vM=(v0+v1)/2
 for g in [g0,g1]:
  A0,N0=basis(v0,g);AM,NM=basis(vM,g);A1,N1=basis(v1,g)
  yield A0,N0;yield 2*AM-Q(1,2)*(A0+A1),2*NM-Q(1,2)*(N0+N1);yield A1,N1

def verify(weights, tensors):
 minimum=None
 for A,N in tensors:
  q=np.array(weights,dtype=object)@A-N
  den=lcm(*(Q(x).denominator for x in q)); nums=np.array([int(Q(x)*den) for x in q],dtype=object)
  val=np.where(nums>=0,low,high)@nums; m=Q(int(min(val)),den*scale)
  minimum=m if minimum is None else min(minimum,m)
 return minimum

def box(v0,v1,g0,g1,old):
 tensors=list(tensor(v0,v1,g0,g1)); As=[];Ns=[]
 for A,N in tensors:
  As.append(af@np.array(A,dtype=float).T);Ns.append(af@np.array(N,dtype=float))
 op=linprog([1,0,0,0,0],A_ub=-np.vstack(As),b_ub=-np.concatenate(Ns),bounds=[(0,1),(0,None),(0,None),(0,None),(None,None)],method='highs')
 row=dict(Vs=list(map(str,[v0,v1])),Gr_mS=list(map(str,[g0,g1])),eta_exact=str(old),eta=float(old),method='R4 inherited')
 if op.success:
  tail=[Q(str(float(x))) for x in op.x[1:]]
  for slack in [.000001,.00001,.0001,.001,.005]:
   eta=Q(str(float(op.x[0]+slack)))
   if eta>=old:break
   weights=[eta,*tail];m=verify(weights,tensors)
   if m>=0:
    row.update(eta=float(eta),eta_exact=str(eta),method='R5 integer tensor',weights_exact=list(map(str,weights)),minimum_exact=str(m));break
 return row
if __name__=='__main__':
 old=json.load(open(d/'r4_moment_bound.json'))['boxes'];rows=[]
 # adaptive refinement of parent boxes; no uncovered design region.
 for p in old:
  v0,v1=map(Q,p['Vs']);g0,g1=[1000*Q(x) for x in p['Gr']]; prior=Q(p['eta_exact'])
  r=box(v0,v1,g0,g1,prior)
  if r["eta"]>.20:
   vm=(v0+v1)/2;gm=(g0+g1)/2
   new=[box(a,b,c,e,Q(r['eta_exact'])) for a,b in [(v0,vm),(vm,v1)] for c,e in [(g0,gm),(gm,g1)]]
   # Retain parent certificate even when children inherit it.
   rows.append(dict(parent=r,children=new))
  else:rows.append(dict(parent=r,children=[]))
  print(p['Vs'],p['Gr'],r['eta'],max(x['eta'] for x in rows[-1]['children'] or [r]),flush=True)
  json.dump(dict(rows=rows,complete=len(rows)==len(old),uniform_eta_upper=max(x['eta'] for p in rows for x in p['children'] or [p['parent']]),cells=len(raw)//7,integer_scale=scale),open(d/'r5_global.json','w'),indent=2)
