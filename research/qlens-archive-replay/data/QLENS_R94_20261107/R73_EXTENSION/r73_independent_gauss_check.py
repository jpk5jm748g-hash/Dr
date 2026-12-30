#!/usr/bin/env python3
"""Independent float precision sanity check (NOT the rigorous proof): 8-point
Gauss-Legendre exact for degree 9 radial / degree 6 axial cell integrands."""
import numpy as np, json,sys
from pathlib import Path
W=Path(__file__).resolve().parent
E=np.load(W/'R70_FROZEN_R67_ALL_MODES.npz')
S=np.load(W/'R70_FROZEN_R69_CARDINAL_SPLINES.npz')
roots, weights=np.polynomial.legendre.leggauss(8)
def basis_at(x, knots, coeff):
 i=int(np.clip(np.searchsorted(knots,x,side='right')-1,0,len(knots)-2))
 t=x-knots[i]
 return ((coeff[0,i]*t+coeff[1,i])*t+coeff[2,i])*t+coeff[3,i]
def cells(knots,left,right):
 return np.r_[left,knots,right]
rblocks=cells(S['r_knots'],0.0,1/40)
zblocks=cells(S['z_knots'],-1/200,1/200)
# Independent tensor Gaussian integration of exact piecewise polynomials.
Sums=np.zeros(14)
for rlow,rhi in zip(rblocks[:-1],rblocks[1:]):
 rnodes=(rhi+rlow)/2 + (rhi-rlow)/2 * roots
 rb=np.stack([basis_at(x,S['r_knots'],S['r_card_coeff']) for x in rnodes])
 rw=weights*(rhi-rlow)/2*rnodes**3
 for zlow,zhi in zip(zblocks[:-1],zblocks[1:]):
  znodes=(zhi+zlow)/2+(zhi-zlow)/2*roots
  zb=np.stack([basis_at(x,S['z_knots'],S['z_card_coeff']) for x in znodes])
  zw=weights*(zhi-zlow)/2
  for c in ['E_r','E_phi','E_z']:
   ec=E[c].reshape(14,10,8)
   ee=np.einsum('ri,mij,zj->mrz',rb,ec,zb,optimize=True)
   Sums+=np.einsum('r,mrz,z->m',rw,abs(ee)**2,zw,optimize=True)
M=4*(Sums[0]+2*sum(Sums[1:]))/((1/40)**4 * (1/100))
ref=json.load(open(W/'R73_GLOBAL_UPPER_CERTIFICATE.json'))
print('Gauss M', format(M,'.17g'),'exact dyadic',format(ref['M_decimal_only_display'],'.17g'),'difference',M-ref['M_decimal_only_display'])
assert abs(M-ref['M_decimal_only_display'])<4e-14
(W/'R73_INDEPENDENT_GAUSS_DIAGNOSTIC.json').write_text(json.dumps({'method':'8-point Gauss per exact bicubic segment (diagnostic only)','M':M,'exact_M_display':ref['M_decimal_only_display'],'difference':M-ref['M_decimal_only_display'],'pass':True}, indent=2)+'\n')
