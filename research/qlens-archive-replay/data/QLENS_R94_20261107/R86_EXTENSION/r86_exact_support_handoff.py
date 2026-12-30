#!/usr/bin/env python3
"""Q-LENS R86: exact-rational modal support and numerical handoff thresholds.
Uses the same verified Bessel bounding formula as R84, no floating point in proof.
"""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json, hashlib, sys
BASE=Path(__file__).resolve().parent
ROOT=BASE.parent if (BASE.parent/'R84_EXTENSION').is_dir() else BASE/'base'
R84=ROOT/'R84_EXTENSION'/'r84_exact_modal_26.py'
sys.path.insert(0,str(R84.parent))
from r84_exact_modal_26 import J_sq_upper_integrated,J_sq_poisson_integrated,B2
u12=J_sq_upper_integrated(12)
u13=J_sq_upper_integrated(13)
tail14=J_sq_poisson_integrated(14)/(1-B2/F(225))
theta26sq=u12/2+u13+2*tail14
theta27sq=u13+2*tail14
eps=F(13,10**6)
# This condition is the full residual TOTAL, not just the numerical Galerkin defect.
def pass_criterion(theta,delta):
 return theta+delta*delta < eps*eps

d26=F(59,10**7) # 5.90e-6
d27=F(12,10**6) # 1.20e-5
assert pass_criterion(theta26sq,d26)
assert pass_criterion(theta27sq,d27)
assert not pass_criterion(theta26sq,d27)
assert not pass_criterion(theta26sq,F(6,10**6))
margin26sq=eps*eps-theta26sq
assert F(592,10**8)**2 < margin26sq < F(593,10**8)**2 # 5.92e-6 to 5.93e-6
oldR81only27=True
obj={
  'version':'R86', 'date_KST':'2026-11-06',
  'scope':'26 Fourier modes {-12..+13} and 27 Fourier modes {-13..+13}; original Maxwell B with rotational equivariance',
  'definition':'d=||Pi_S c - B_h Q_h||_L2 /sqrt(C), e=||(B-B_h)Q_h||_L2 /sqrt(C)',
  'identity':'eta_w(Q_h)^2 = tau(S)^2 + ||Pi_S c-B Q_h||_2^2 / C, assuming Q_h and B_h Q_h supported in S',
  'theta26_squared_upper_numerator':str(theta26sq.numerator),
  'theta26_squared_upper_denominator':str(theta26sq.denominator),
  'theta27_squared_upper_numerator':str(theta27sq.numerator),
  'theta27_squared_upper_denominator':str(theta27sq.denominator),
  'target_squared_numerator':str((eps*eps).numerator),
  'target_squared_denominator':str((eps*eps).denominator),
  '26mode_certified_robust_handoff_condition_V_m':'d+e <= 5.90e-6',
  '26mode_total_residual_bound_squared_minus_target_squared_numerator':str((theta26sq+d26*d26-eps*eps).numerator),
  '26mode_total_residual_bound_squared_minus_target_squared_denominator':str((theta26sq+d26*d26-eps*eps).denominator),
  'R81_27mode_handoff_condition_V_m':'d+e <= 1.20e-5',
  '27mode_criterion_with_old_condition':'PASS',
  '26mode_criterion_with_old_27mode_condition':'FAIL',
  '26mode_criterion_with_new_condition':'PASS',
  '26mode_criterion_with_6e_minus6':'FAIL',
  'upper_bound_26mode_handoff_dplusE_sq':str(margin26sq),
  'strict_threshold': 'sqrt( eps^2-theta26sq ) in (5.92e-6,5.93e-6) V/m',
  'dependency_sha256':{
   'R84_EXTENSION/r84_exact_modal_26.py':hashlib.sha256(R84.read_bytes()).hexdigest(),
   'R85_EXTENSION/r85_optimal_angular_lower.py':hashlib.sha256((ROOT/'R85_EXTENSION/r85_optimal_angular_lower.py').read_bytes()).hexdigest(),
  },
  'computed_field_handoff_criterion_verified':False,
  'exact_fraction_proof_passed':True,
}
out=BASE/'R86_EXACT_HANDOFF_CERTIFICATE.json'
out.write_text(json.dumps(obj,indent=2)+'\n')
print('R86 EXACT RATIONAL BUDGET: PASS')
print('theta26² upper',float(theta26sq))
print('theta27² upper',float(theta27sq))
print('d+e threshold max',float(margin26sq)**.5)
print('26 pass d+e = 5.90e-6',pass_criterion(theta26sq,d26))
print('26 fail R81 old 1.20e-5',not pass_criterion(theta26sq,d27))
print('27 pass R81 old 1.20e-5',pass_criterion(theta27sq,d27))
print('certificate',out)
