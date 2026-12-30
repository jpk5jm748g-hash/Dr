#!/usr/bin/env python3
"""Independent exact-rational verifier of 28-output Hermitian tomography Gram structure."""
import sympy as s
import itertools, json
from pathlib import Path
R=s.Rational
rows=[]
for i in range(4):
 r=[s.S.Zero]*16;r[i]=R(1,7);rows.append(r)
pairs=list(itertools.combinations(range(4),2))
for idx,(i,j) in enumerate(pairs):
 for cos,sin in [(1,0),(0,1),(-1,0),(0,-1)]:
  r=[s.S.Zero]*16
  r[i]=r[j]=R(1,14)
  r[4+idx]=s.sqrt(2)*R(cos,14)
  r[10+idx]=-s.sqrt(2)*R(sin,14)
  rows.append(r)
A=s.Matrix(rows)
Gram=s.simplify(A.T*A)
# diag block=(3I+J)/49; 12 offdiag=(1/49)I
T=s.zeros(16)
for i in range(4):
 for j in range(4):T[i,j]=R(4,49) if i==j else R(1,49)
for i in range(4,16):T[i,i]=R(1,49)
assert Gram==T
assert A.rank()==16
sigs=Gram.eigenvals()
assert sigs=={R(1,7):1,R(3,49):3,R(1,49):12}
cert={'exact_Gram_verified':True,'exact_rank':int(A.rank()),'exact_eigenvalues':{'1/7':1,'3/49':3,'1/49':12},'exact_smallest_singular':'1/7','note':'Linear map from Frobenius-orthonormal Hermitian coordinates to 28 real output intensities.'}
p=Path(__file__).parent/'data'/'R28_EXACT_AUDIT.json';p.write_text(json.dumps(cert,indent=2))
print('R28 EXACT AUDIT PASS:',cert)
