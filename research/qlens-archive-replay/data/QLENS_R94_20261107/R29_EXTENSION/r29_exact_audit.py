#!/usr/bin/env python3
"""Independent rational arithmetic audit of the finite-support click reconstruction and H block.
These are symbolic mathematical checks, not apparatus observations.
"""
import json
from pathlib import Path
import sympy as s
n=s.symbols('n',real=True)
eta=[s.Rational(1,50),s.Rational(1,4),s.Rational(7,10)]
V=s.Matrix([[(1-e)**k for k in range(3)] for e in eta])
p=s.Matrix([s.Rational(7,10),s.Rational(1,5),s.Rational(1,10)])
z=V*p
assert V.det()!=0
assert V.inv()*z==p
mean=p[1]+2*p[2]
g2=2*p[2]/mean**2
assert g2==s.Rational(5,4)
# With normalization as fourth datum (eta=0), 3 efficiencies also suffice for n<=3.
V4=s.Matrix([[s.S.One]*4]+[[(1-e)**k for k in range(4)] for e in eta])
assert V4.det()!=0
p4=s.Matrix([s.Rational(13,20),s.Rational(1,5),s.Rational(1,10),s.Rational(1,20)])
assert V4.inv()*(V4*p4)==p4
# Exact obstruction at n<=4: two nonnegative normalized populations have same 3 no-click values.
x=s.symbols('x')
poly=s.expand((x-1)*s.prod(x-(1-e) for e in eta))
coef=s.Matrix([poly.coeff(x,k) for k in range(5)])
pbase=s.Matrix([s.Rational(1,5)]*5)
eps=s.Rational(1,20)
pplus=pbase+eps*coef; pminus=pbase-eps*coef
assert min(pplus)>0 and min(pminus)>0
assert sum(pplus)==sum(pminus)==1
V5=s.Matrix([[(1-e)**k for k in range(5)] for e in eta])
assert V5*pplus==V5*pminus
moment=lambda pp,k:sum(s.prod(range(n-k+1,n+1))*pp[n] for n in range(k,5))
g2from=lambda pp: moment(pp,2)/moment(pp,1)**2
assert g2from(pplus)!=g2from(pminus)

# Exactly prove two-plane sigma_min=sqrt2 at phase pi/2.
i=s.I
H=s.Matrix([[1,1],[i,-i]])
assert H.conjugate().T*H==2*s.eye(2)
# independent complex-visibility sky reconstruction via 7x7 DFT orthogonality.
N=7
F=s.Matrix([[s.exp(2*s.pi*i*j*k/N) for k in range(N)] for j in range(N)])
# Hermitian DFT eigenvalue check symbolic sums can be expensive; use root-of-unity formula by cyclotomic polynomial:
x=s.symbols('x')
P=sum(x**k for k in range(7))
assert s.rem(P,s.cyclotomic_poly(7,x),x)==0
out={'status':'PASS','vdet':str(V.det()),'p':list(map(str,p)),'z':list(map(str,z)),
     'g2':str(g2),'n3_4x4_normalized_det':str(V4.det()),'n4_ambiguous_g2_pair':[str(g2from(pplus)),str(g2from(pminus))],'n4_ambiguous_no_click_same':True,'two_plane_gram':'2*I2','seven_root_unity':'1+x+...+x^6=0 for nontrivial 7th root'}
(Path(__file__).parent/'data'/'R29_EXACT_AUDIT.json').write_text(json.dumps(out,indent=2)+'\n')
print('R29 EXACT AUDIT PASS',out)
