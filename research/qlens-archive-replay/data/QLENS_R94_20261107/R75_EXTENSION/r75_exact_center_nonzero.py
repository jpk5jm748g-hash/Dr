#!/usr/bin/env python3
"""Exact dyadic certificate of R74 14x10 Chebyshev E_phi at q3/q5 shared node."""
from fractions import Fraction as F
from pathlib import Path
import json,hashlib
import numpy as np
p=Path(__file__).resolve().parent
arr=p/'R74_EXTENSION'/'R74_TE0_14x10_SOLUTION.npz'
a=np.load(arr)['E_phi'];assert a.shape==(14,10)
u=F(13,28); v=F(-1,10)
x=2*u*u-1;z=v

def Ts(t,n):
 out=[F(1),t]
 while len(out)<n:out.append(2*t*out[-1]-out[-2])
 return out[:n]
tr=Ts(x,14);tz=Ts(z,10)
real=F(0);imag=F(0)
for i in range(14):
 for j in range(10):
  c=a[i,j];v=u*tr[i]*tz[j]
  real+=F(float(c.real))*v
  imag+=F(float(c.imag))*v
assert F(25747709604,10**11)<real<F(25747709605,10**11) # check
assert F(51045240712,10**11)<imag<F(51045240713,10**11)
out={'claim':'nonzero R74 stored binary64 Chebyshev E_phi at a target/source shared Gauss node, exact dyadic-rational arithmetic',
 'center_cell_indices_0based':[6,4], 'r_over_a':str(u),'z_coordinate_m':'-1/2000','x_cheb_radial':str(x),'x_cheb_axial':str(z),
 'E_real_strict_interval':['0.25747709604','0.25747709605'],'E_imag_strict_interval':['0.51045240712','0.51045240713'],
 'exact_real_num_digits':len(str(real.numerator)),'exact_imag_num_digits':len(str(imag.numerator)),
 'exact_center_nonzero':bool(real!=0 and imag!=0), 'npz_sha256':hashlib.sha256(arr.read_bytes()).hexdigest()}
(p/'R75_EXACT_CENTER_CERTIFICATE.json').write_text(json.dumps(out,indent=2)+'\n')
print(out)
