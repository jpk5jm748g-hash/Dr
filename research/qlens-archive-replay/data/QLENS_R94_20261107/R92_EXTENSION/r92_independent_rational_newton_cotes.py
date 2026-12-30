#!/usr/bin/env python3
"""Independent exact rational whole-volume spline-Gram replay.
Uses degree-9 interpolatory Newton-Cotes (r) and degree-6 (z),
NOT the antiderivative moment expansion used by main R92 certificate.
Binary64 spline polynomials and knots treated exactly as dyadic rationals.
"""
from pathlib import Path
from fractions import Fraction as F
import numpy as np, json, hashlib
import r92_exact_gram_corrected_array as main
HERE=Path(__file__).resolve().parent
z=np.load(main.CARD)

def w_interpolatory(n):
  x=[F(j,n-1) for j in range(n)]
  weights=[]
  for i in range(n):
    p=[F(1)];di=F(1)
    for j in range(n):
      if j==i:continue
      # polynomial p(t)*(t-x[j])
      nxt=[F(0)]*(len(p)+1)
      for k,a in enumerate(p):nxt[k]-=a*x[j];nxt[k+1]+=a
      p=nxt;di*=x[i]-x[j]
    weights.append(sum((a/F(k+1) for k,a in enumerate(p)),F(0))/di)
  assert sum(weights)==1
  for k in range(n):assert sum((weights[j]*x[j]**k for j in range(n)),F(0))==F(1,k+1)
  return x,weights

def nc_gram(c,x,lo,hi,pow,scale):
  xx=[main.f64(v) for v in x];points=[lo,*xx,hi]; n=len(xx)
  nodes,weights=w_interpolatory(pow+7) # degree 9 for r, degree 6 for z
  G=[[F(0) for _ in range(n)] for _ in range(n)]
  for s in range(len(points)-1):
   xlo,xhi=points[s:s+2];d=xhi-xlo
   k=max(0,min(s-1,n-2));anchor=xx[k]
   cc=[[main.f64(c[3-j,k,i]) for j in range(4)] for i in range(n)]
   for tau,w in zip(nodes,weights):
     u=xlo+d*tau-anchor;xactual=xlo+d*tau
     powers=[F(1),u,u*u,u*u*u]
     basis=[sum((cc[i][j]*powers[j] for j in range(4)),F(0)) for i in range(n)]
     fac=w*d*(xactual**pow)/scale
     for i in range(n):
       for j in range(i,n):
         G[i][j]+=fac*basis[i]*basis[j]
         if i!=j:G[j][i]+=fac*basis[i]*basis[j]
  return G

def run():
  aa=F(1,40);ll=F(1,100)
  R=nc_gram(z['rcard_c'],z['rcard_x'],F(0),aa,3,aa**4)
  Z=nc_gram(z['zcard_c'],z['zcard_x'],-ll/2,ll/2,0,ll)
  R2=main.exact_piecewise_gram(z['rcard_c'],z['rcard_x'],F(0),aa,3,aa**4)
  Z2=main.exact_piecewise_gram(z['zcard_c'],z['zcard_x'],-ll/2,ll/2,0,ll)
  assert R==R2 and Z==Z2
  print('R92 independently exact NC Gram matrices match both 16x16 and 12x12: PASS')
  out={'proof':'Independent exact interpolatory quadrature using degree-9 and degree-6 Newton-Cotes rules on each spline segment; polynomial degree 9 (r^3 times cubic times cubic) and 6 (cubic times cubic) exact',
       'nodes_r_per_cell':10,'nodes_z_per_cell':7,'r_matrix_size':[16,16],'z_matrix_size':[12,12],
       'exact_rational_entrywise_identity':True,
       'frozen_basis_sha256':hashlib.sha256(main.CARD.read_bytes()).hexdigest()}
  (HERE/'R92_INDEPENDENT_EXACT_GRAM_REPLAY.json').write_text(json.dumps(out,indent=2)+'\n')

if __name__=='__main__':run()
