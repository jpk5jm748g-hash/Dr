#!/usr/bin/env python3
"""Independent symbolic derivative check, exactly rational local polynomial
reconstruction check at two points, and even-moment symmetry check."""
import json
from pathlib import Path
from fractions import Fraction as Q
import sympy as sp
import r76_exact_polynomial_log_panel as r
P=Path(__file__).resolve().parent
u,v=sp.symbols('u v',positive=True)
F=u*v*sp.log(sp.sqrt(u*u+v*v))-sp.Rational(3,2)*u*v + u*u*sp.atan(v/u)/2 +v*v*sp.atan(u/v)/2
assert sp.simplify(sp.diff(F,u,v)-sp.log(sp.sqrt(u*u+v*v)))==0

def ts(z,n):
 a=[Q(1),z]
 while len(a)<n:a.append(2*z*a[-1]-a[-2])
 return a[:n]
results=[]
for x,y in [(Q(1,3),Q(-2,5)),(Q(-3,5),Q(4,7)),(Q(0),Q(0))]:
 rr=(Q(13)+x)/28;zz=(y-1)/10
 X=2*rr*rr-1
 tr=ts(X,14);tz=ts(zz,10)
 er=Q(0);ei=Q(0)
 for i in range(14):
  for j in range(10):
   er+=Q(float(r.coeff[i,j].real))*tr[i]*tz[j]*rr
   ei+=Q(float(r.coeff[i,j].imag))*tr[i]*tz[j]*rr
 chi_r=Q(-1,2)*rr**2/(1+Q(3,100)**2)
 chi_i=-chi_r*Q(3,100)
 direct_r=chi_r*er-chi_i*ei
 direct_i=chi_r*ei+chi_i*er
 pol_r=sum((r.Pr[p][q]*x**p*y**q for p in range(r.nr) for q in range(r.nz)),Q(0))
 pol_i=sum((r.Pi[p][q]*x**p*y**q for p in range(r.nr) for q in range(r.nz)),Q(0))
 assert direct_r==pol_r and direct_i==pol_i
 results.append({'local_coordinates':[str(x),str(y)],'exact_polynomial_equals_chebyshev':True})
# odd monomial moments are zero due to box reflection symmetry.
assert r.M(1,0)==r.lin() and r.M(0,1)==r.lin()
# Connection: scaled constant moment times h*b should enclose same J integral.
m00=r.eval_lin(r.M(0,0));hb=r.h*r.b
assert r.old.mul(m00,r.old.exact(hb))[0] < r.old.J[1]
assert r.old.mul(m00,r.old.exact(hb))[1] > r.old.J[0]
print(json.dumps({'symbolic_antiderivative_mixed_second_derivative':True,
'geometry_moment_crosscheck_overlap':True,'polynomial_exact_crosschecks':results},indent=2))
(P/'R76_INDEPENDENT_SYMBOLIC_AUDIT.json').write_text(json.dumps({'symbolic_antiderivative_mixed_second_derivative':True,'geometry_moment_crosscheck_overlap':True,'polynomial_exact_crosschecks':results},indent=2)+'\n')
