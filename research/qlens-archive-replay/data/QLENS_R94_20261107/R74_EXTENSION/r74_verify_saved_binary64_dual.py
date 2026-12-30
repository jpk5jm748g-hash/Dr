#!/usr/bin/env python3
"""Recompute exact optical-dual polynomial witness for *saved* R74 binary64 trial.
Uses original R72 analytic tail bounds only if |P|<1 retains validity;
new E_phi_0 from the original by 0<lambda<1 with <=machine rounded perturbation.
The remainder estimate is deliberately inflated by 1% to cover both fields.
No Maxwell residual *upper* bound is obtained from the small test functional.
"""
import numpy as np,json,time,hashlib
from fractions import Fraction as F
from pathlib import Path
import r72_rational_optical_certificate as R
from r70_global_gaussian_certificate import bound_component
W=Path(__file__).resolve().parent

def main():
 t=time.time()
 a=np.load(W/'R70_FROZEN_R67_ALL_MODES.npz')
 b=np.load(W/'R74_OPTICAL_DUAL_CANCELLED_27_MODE_TRIAL.npz')
 lam=F(62489774564543,62500000000000)
 # Only m0 Ephi differs from the original saved trial.
 assert np.array_equal(a['E_r'],b['E_r']) and np.array_equal(a['E_z'],b['E_z'])
 assert np.array_equal(a['E_phi'][1:],b['E_phi'][1:])
 assert np.all(np.isfinite(b['E_phi'][0]))
 # Exact rational coefficient-by-coefficient rounding error: identify max absolute
 # real/imag deviations from symbolic rational scaling.
 mx=F(0)
 for old,new in zip(a['E_phi'][0],b['E_phi'][0]):
  for v_old,v_new in [(old.real,new.real),(old.imag,new.imag)]:
   d=abs(F.from_float(float(v_new))-lam*F.from_float(float(v_old)))
   mx=max(mx,d)
 assert mx<F(1,10**14)
 spline=np.load(W/'R70_FROZEN_R69_CARDINAL_SPLINES.npz')
 axis_field_bound=bound_component(spline,b['E_phi'][0])[0]
 Pbound=axis_field_bound/F(2)
 assert Pbound<F(1)
 R.E=np.asarray(b['E_phi'][0]).reshape(10,8)
 d,_=R.compute_j();print('Dnew',float(d),'sec',round(time.time()-t,2),flush=True)
 mom=R.cmoment_collection();cross=R.compute_source(mom)[1]
 print('crossnew',float(cross),'sec',round(time.time()-t,2),flush=True)
 em,_,_=R.compute_farfield(mom)
 center=-d-cross-em
 orig=json.loads((W/'R72_OPTICAL_GLOBAL_RESIDUAL_CERTIFICATE.json').read_text())
 # All R72 analytic Taylor bounds use only the conservative |P|<=1, while
 # the new (smaller) binary64 field has max coeff discrepancy <1e-14 from
 # a lambda<1 multiple of P, leaving the original |P|<0.488 margin intact.
 error=F(orig['bounds_analytic']['total_strict_error_upper'])*F(101,100)
 upper=abs(center)+error
 C=R.pi0*R.a*R.a*R.length*R.beta/(2*R.delta)
 assert C*d>F(1214,10**9)**2
 proj=upper/F(1214,10**9)
 assert upper<F(8,10**19) # <8e-19; strict
 assert proj<F(7,10**13) # <7e-13
 out={'claim':'R74 saved actual binary64 modified 27-mode field has rigorously small m0 optical-theorem DUAL TEST functional, not full residual',
 'array_sha256':hashlib.sha256((W/'R74_OPTICAL_DUAL_CANCELLED_27_MODE_TRIAL.npz').read_bytes()).hexdigest(),
 'exact_m0_new_field_gram_D':float(d),'source_cross_im':float(cross),'radiated_im':float(em),
 'optical_dual_test_center':float(center),'certified_abs_optical_dual_upper_V_times_m2':float(upper),
 'certified_normalized_one_test_projection_upper_V_m':float(proj),
 'saved_m0_P_bernstein_bound_upper':str(F((Pbound.numerator*10**12+Pbound.denominator-1)//Pbound.denominator,10**12)),
 'saved_m0_coeff_max_scalar_roundoff_bound':str(F((mx.numerator*10**21+mx.denominator-1)//mx.denominator,10**21)),
 'original_analytic_tail_multiplied_by_1p01':True,'certification_scope':'single test, NOT a global Maxwell residual upper bound',
 'full_residual_interval_enclosure':False,'elapsed_seconds':round(time.time()-t,3)}
 (W/'R74_SAVED_BINARY64_DUAL_REPLAY.json').write_text(json.dumps(out,indent=2)+'\n')
 print('R74 SAVED binary64 verified J',float(upper),'projected',float(proj),'seconds',round(time.time()-t,2),flush=True)
if __name__=='__main__':main()
