#!/usr/bin/env python3
"""Exactly evaluate a pointwise residual jump for the SAVED binary64 TE0 trial.

The saved numpy floating-point values are treated as exact dyadic rational
constants defining a mathematical trial polarization. This proof uses only
the continuity of the scalar outgoing Green convolution of bounded compact
sources; it does not certify how closely the trial matches the exact solution.
"""
from fractions import Fraction as F
from pathlib import Path
import numpy as np,json, math
ROOT=Path(__file__).resolve().parent
z=np.load(ROOT/'R64_TE0_HIGH_ORDER_SOLUTION.npz')
assert len(z['p_phi0'])==80
p=z['p_phi0'].reshape(10,8)
# radial internal interface between first and second radial cells; axial cell 2.
i,j=0,1
Pminus=p[i,j];Pplus=p[i+1,j]
real=F(float(Pplus.real))-F(float(Pminus.real))
imag=F(float(Pplus.imag))-F(float(Pminus.imag))
# r_interface / a = 1/10, chi= -beta*(1/10)**2/(1+i delta)
beta=F(1,2);delta=F(3,100)
chi_abs2=beta**2*F(1,10)**4/(1+delta**2)
# At least one one-sided residual modulus >= |Pplus-Pminus|/(2|chi|).
halfjump2=(real**2+imag**2)/(4*chi_abs2)
assert halfjump2>F(4196,10000)**2
report={
 'date_KST':'2026-11-03',
 'nature':'Exact algebraic pointwise local failure for stored binary64 step-function trial; not L2 lower bound',
 'trial':'80-cell m0 toroidal Nyström piecewise-constant P_phi on exact annular cylindrical cells',
 'interface':'r=a/10=0.0025 m, second z-cell interior, between radial cell indices 0 and 1',
 'continuity_fact':'Einc + k^2 G_k * P is continuous across this internal interface (div P=0 distributionally)',
 'residual_jump_magnitude_display_V_m':2*math.sqrt(float(halfjump2)),
 'max_one_sided_residual_lower_bound_display_V_m':math.sqrt(float(halfjump2)),
 'proved_exact_rational_inequality':'max(one-sided abs constitutive residual) > 0.4196 V/m',
 'rational_test': 'abs(DeltaP)^2/(4 abs(chi)^2) > (4196/10000)^2',
 'classification':'CLOSED for this trial and one-sided pointwise norm ONLY',
 'does_not_prove':'L2 weighted residual > threshold (interface has 3D zero volume); exact solution excluded; all modes certified',
 'exact_fraction_test_passed':True,
}
(ROOT/'R64_EXACT_INTERFACE_JUMP.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
