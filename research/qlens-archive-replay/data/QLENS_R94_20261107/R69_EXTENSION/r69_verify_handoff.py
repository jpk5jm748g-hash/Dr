#!/usr/bin/env python3
"""Exact dyadic verification of the norm of R68 stored m=0 coefficients.
The R68 *separate* dual witness certifies a sampled min residual > 5e-4 V/m.
If ||M_cont-M_q||_2 < 1.4e-4 and ||u||<3.5, triangle inequality implies
sampled continuum residual > 1e-5 V/m for this u (NOT continuum L2 norm).
"""
from fractions import Fraction as F
from pathlib import Path
import numpy as np, json,hashlib
D=Path(__file__).parent
p=D/'R69_FROZEN_R68_M0_COEFFICIENTS.npz'
u=np.load(p)['u']
assert u.shape==(240,) and u.dtype==np.complex128
sq=sum(F.from_float(float(a.real))**2 + F.from_float(float(a.imag))**2 for a in u)
assert sq<F(49,4)
assert F(1,2000)-F(7,2)*F(14,100000)==F(1,100000)
res={'scope':'conditional transfer for R68 stored m=0 u; sampled norm only',
'source_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),
'squared_norm_strict_less_than':'49/4',
'exact_norm_squared_numerator':str(sq.numerator),
'exact_norm_squared_denominator':str(sq.denominator),
'R68_external_discrete_lower_bound_gt':'1/2000 V/m',
'if_operator_2norm_error_strict_less_than':'14/100000',
'then_continuum_sample_residual_strict_greater_than':'1/100000 V/m',
'outward_interval_operator_error_certified':False,
'weighted_continuum_L2_certified':False}
(D/'R69_CONDITIONAL_HANDOFF_CERTIFICATE.json').write_text(json.dumps(res,indent=2)+'\n')
print('DYADIC_COEFF_NORM_PASS ||u||<3.5')
print('EXACT_HANDOFF_PASS 5e-4-(3.5)*(1.4e-4)=1e-5; strict prerequisites needed')
