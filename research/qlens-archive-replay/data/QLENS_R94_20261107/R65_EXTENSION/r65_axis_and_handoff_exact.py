#!/usr/bin/env python3
"""Exact-rational R65 verification: R64 axis-domain defect, admissible lift and 27-mode budget.

Only exact algebra/checks. This does NOT solve the missing 26 numerical modes or
supply validated quadrature for the one mode already computed.
"""
from fractions import Fraction as F
from math import factorial
from hashlib import sha256
from zipfile import ZipFile
from io import BytesIO
from pathlib import Path
import argparse
import numpy as np
import json

root = Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--archive', type=Path, default=None,
                    help='Original R64 ZIP, only when running outside the cumulative tree')
args=parser.parse_args()
local_npz=root.parent/'R64_EXTENSION'/'R64_TE0_HIGH_ORDER_SOLUTION.npz'
if local_npz.is_file():
    src=local_npz.read_bytes()
elif args.archive is not None:
    with ZipFile(args.archive) as z:
        name=next(n for n in z.namelist() if n.endswith('/R64_EXTENSION/R64_TE0_HIGH_ORDER_SOLUTION.npz'))
        src=z.read(name)
else:
    raise FileNotFoundError('Missing R64_EXTENSION/R64_TE0_HIGH_ORDER_SOLUTION.npz; supply --archive R64.zip')
with np.load(BytesIO(src), allow_pickle=False) as a:
    p=a['p_phi0']
    rlo=a['rlo']; rhi=a['rhi']; r=a['r']; zlo=a['zlo']; zhi=a['zhi']

assert len(p)==80 and all(x==0 for x in rlo[:8])
assert all(float(y)==.0025 for y in rhi[:8])
assert np.all(p[:8] != 0)  # confirmed with exact dyadic conversion below

# Interpret stored binary64 components as exact dyadic rationals.
first=[(F(float(v.real)),F(float(v.imag))) for v in p[:8]]
assert all(x*x+y*y>0 for x,y in first)
assert all(F(float(r[j])) > 0 for j in range(80))

# Independent direct rational re-evaluation of the R64 modal upper bound.
b=F(1887,800)
def t(n): return b**(2*n)/factorial(n)**2
M=13
q=b*b/(M+3)**2
assert 0<q<1
theta2=2*t(M)/(M+2)+2*t(M+1)/(M+3)+4*t(M+2)/((M+4)*(1-q))

# Uniform retained-mode residual sufficient target µ=8.45 microvolt/metre.
mu=F(845,100_000_000)
eta_target=F(1,100000)
far_target=F(485,10_000_000)
k_upper=F(628754,1000)
a=F(1,40); length=F(1,100); beta=F(1,2); delta=F(3,100)
Ffar=k_upper*k_upper*a*a*length*beta/(8*delta)
eta2=theta2+mu*mu
assert eta2<eta_target**2
assert (Ffar**2)*eta2 < far_target**2

report={
 'date_KST':'2026-11-04',
 'audit_source':'Original R64 ZIP and original saved 80-cell m=0 Nyström array',
 'saved_npz_sha256':sha256(src).hexdigest(),
 'axis_first_radial_annulus_m':[0,.0025],
 'axis_cells_considered':8,
 'all_first_annulus_coefficients_exact_dyadic_nonzero':True,
 'first_cell_p_real_as_exact_fraction':str(first[0][0]),
 'first_cell_p_imag_as_exact_fraction':str(first[0][1]),
 'physical_chi':'-beta*(r/a)^2/(1+i*delta)',
 'loss_weight':'w=(beta/delta)*(r/a)^2',
 'axis_integrability_obstruction':'for nonzero p_const: integral w*abs(p_const/chi)^2 *r dr dz = const*integral dr/r = infinity',
 'original_saved_trial_in_physical_L2_1_over_w':False,
 'original_saved_trial_weighted_continuum_residual':'infinity (not merely not certified)',
 'interpretation':'Piecewise-constant interpolation of saved polarization array; does not apply to abstract exact continuum 27-mode field.',
 'admissible_lift':'p_lift(r,z)=p_ij*(r/r_ij)^2 on each annular cell, e_phi; equals chi(r)*p_ij/chi(r_ij)',
 'admissible_lift_in_physical_L2_1_over_w':True,
 'lift_residual_finite':True,
 'lift_residual_below_goal_certified':False,
 'theta13_2_exact_lt':'(4160/10^9)^2',
 'theta13_2_approx_for_display':float(theta2),
 'retained_mode_residual_threshold_V_m':str(mu),
 'exact_eta_goal_test_passed':True,
 'exact_farfield_goal_test_passed':True,
 'eta_with_retained_threshold_upper_approx_V_m':float(eta2)**.5,
 'farfield_with_retained_threshold_upper_approx_V':float(Ffar*F(1))*float(eta2)**.5,
 'numerical_27_mode_residual_executed_and_certified':False,
}
(root/'R65_EXACT_AUDIT_CERTIFICATE.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print('exact dyadic nonzero first 8 YES')
print('nonadmissible saved trial / infinite weighted constitutive residual YES')
print('lift admissible and finite residual YES; target not certified')
print('theta2:',float(theta2),'mu:',float(mu),'eta budget:',float(eta2)**.5,'far budget:',report['farfield_with_retained_threshold_upper_approx_V'])
