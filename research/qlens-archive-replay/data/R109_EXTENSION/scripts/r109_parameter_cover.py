#!/usr/bin/env python3
"""Explicit uniform R41 source-defect continuity modulus, no fictitious cover."""
from fractions import Fraction as F
from pathlib import Path
import json,math
O=Path(__file__).resolve().parents[1]/'results'
a0,a1,L0,L1,b1=map(F,['.02475','.02525','.0099','.0101','.525']);T=F('.104');piU=F('3.14159265358980');piL=F('3.14159265358979');kU=2*piU*30_000_000_000/299792458
assert F('1.05')**2*(1-F('.303')**2)>1
V=piU*a1*a1*L1;RD2=a1*a1+(L1/2)**2;RD=F('.026');assert RD**2>RD2
# Upper roots by exact integer comparison, in SI units.
def rootup(x):
 n=math.isqrt((x*10**24).numerator//(x*10**24).denominator)+1;r=F(n,10**12);assert r*r>x;return r
sqrtV=rootup(V);fac=18*rootup(2/(piL*a0*a0*L0));a_coeff=2*b1/a0;angle=b1*sqrtV*kU*RD*F('1.05')
# ||d_theta-d_ref|| <= (1+||t||infty)*(sqrtV*(dBeta+b1*dDelta+a_coeff*dA)+b1 sqrt(2pi*a1*L1*dA+pi*a1^2*dL)) + angle*dAlpha.
res={'scope':'exact rational upper coefficients for all R41 parameter pairs, same k and twisted cube; an actual finite accepted covering is NOT computed','sqrt_Vmax_upper':float(sqrtV),'radial_amplitude_coefficient':float(a_coeff),'radial_symmetric_difference_coefficient':float(2*piU*a1*L1),'axial_symmetric_difference_coefficient':float(piU*a1*a1),'incident_angle_coefficient':float(angle),'common_weighted_residual_factor':float(fac),'exact_rational':{'sqrtV':str(sqrtV),'radial_amplitude':str(a_coeff),'radial_symdiff':str(2*piU*a1*L1),'axial_symdiff':str(piU*a1*a1),'angle':str(angle),'factor':str(fac)}}
(O/'R109_PARAMETER_COVER.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
