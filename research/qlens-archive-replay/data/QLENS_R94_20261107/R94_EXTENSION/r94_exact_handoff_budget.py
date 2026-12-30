#!/usr/bin/env python3
"""Exact rational sufficient Hilbert-space spatial-handoff tolerance,
conditional on an independently certified norm error, with no claim such error
has been computed for a saved NPZ.
"""
import json,hashlib,math
from pathlib import Path
from fractions import Fraction as F
base=Path(__file__).resolve().parent.parent
source=json.loads((base/'R91_EXTENSION/R91_ADAPTIVE_EXACT_OPERATOR_CERTIFICATE.json').read_text())
U={int(j):F(int(v[0]),int(v[1])) for j,v in source['all_bessel_integral_upper_exact_fraction'].items()}
from math import factorial
CAP=F(1887,800);T15=2*CAP**30/F(factorial(15)**2*17)/(1-CAP*CAP/16**2)
TH=U[12]/2+U[13]+F(3,2)*U[14]+2*T15
M=F(295027,500);G=(M-1)/(M+1)
r93=json.loads((base/'R93_EXTENSION/R93_20x16_EXACT_GRAM_AND_CONTINUUM_POLYNOMIAL.json').read_text())
R0=F(r93['initial_source_defect_upper_rational'])
EPS=F(13,10**6)
# outward rounded 1e-12 upper for sqrt residual squared
ceil=lambda z: -((-z.numerator)//z.denominator)
rows=[]
for n in [4659,4900,5000,5250,5500,6000,7000]:
 u=TH+4*R0**2*G**(2*n)
 assert u<EPS**2
 ub=F(math.isqrt(ceil(u*10**24))+1,10**12)
 assert ub**2>u
 maxdelta=(EPS-ub)/M
 accepted=F(7,10**10) if n==4659 else F(2,10**9)
 if n==4659:accepted=F(76,10**11)
 if n==4900:accepted=F(23,10**10)
 if n==5250:accepted=F(27,10**10)
 if n==5000:accepted=F(25,10**10)
 if n==5500:accepted=F(27,10**10)
 if n>=6000:accepted=F(27,10**10)
 assert ub+M*accepted<EPS,(n,float(ub),float(maxdelta),float(accepted))
 rows.append({'n':n,'eta_exact_operator_upper_rational':str(ub), 'eta_operator_upper_Vm':float(ub), 'certified_spatial_L2_relative_error_max_Vm':float(maxdelta),
 'public_sufficient_delta_rational':str(accepted),'public_sufficient_delta_Vm':float(accepted),
 'strict_sufficient_inequality':bool((ub+M*accepted)<EPS)})
print('theta sqrt upper diagnostic',math.sqrt(float(TH)))
for q in rows:print(q['n'],q['eta_operator_upper_Vm'],q['public_sufficient_delta_Vm'],'max',q['certified_spatial_L2_relative_error_max_Vm'])
O={'version':'R94','type':'exact_rational_continuum_to_saved_field_handoff_budget','B_norm_certified_strict_lt':str(M),'theta_rational':str(TH), 'initial_projected_defect_upper':str(R0),'target':str(EPS),'cases':rows,
'correct_condition':'For any actual numerical field Qnum, if ||Qnum-Qcorr_n||_L2/sqrt(C) <= public_delta, then eta_w(sqrt(w) Qnum) < target by the triangle inequality and ||B||<M.',
'operator_expression_still_not_numerically_evaluated':True,'numerical_field_to_operator_field_error_verified':False,
'unconditional_original_R93_NPZ_target_claim':False}
p=base/'R94_EXTENSION/R94_EXACT_HANDOFF_BUDGET.json';p.write_text(json.dumps(O,indent=2)+'\n')
