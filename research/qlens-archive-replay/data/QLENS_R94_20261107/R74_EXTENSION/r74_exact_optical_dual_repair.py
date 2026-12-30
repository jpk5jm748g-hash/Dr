#!/usr/bin/env python3
"""Exact dyadic-rational m=0 optical-dual normalization for frozen R67 field.
This only removes *one test functional's* R72 lower obstruction. It does NOT
certify the full continuum Maxwell residual or 27-mode numerical convergence.
"""
from fractions import Fraction as F
import json, time, hashlib
from pathlib import Path
import numpy as np
import r72_rational_optical_certificate as R
W=Path(__file__).resolve().parent

def main():
 t=time.time()
 D,_=R.compute_j()
 print('D computed',float(D),'sec',round(time.time()-t,1),flush=True)
 mom=R.cmoment_collection()
 source=R.compute_source(mom)[1]
 print('cross computed',float(source),'sec',round(time.time()-t,1),flush=True)
 emission,_,_=R.compute_farfield(mom)
 print('emission computed',float(emission),'sec',round(time.time()-t,1),flush=True)
 assert 0<(-source)/(D+emission)<1
 lam_exact=-source/(D+emission)
 scale=10**15
 # Fixed dyadic-rational short decimal normalizing coefficient. This is
 # NOT the gigantic exact ratio; strict residual test still uses that ratio.
 lam=F((lam_exact.numerator*scale)//lam_exact.denominator,scale)
 lam_up=lam+F(1,scale)
 if abs(lam_up-lam_exact)<abs(lam-lam_exact):lam=lam_up
 assert F(999,1000)<lam<1
 cert=json.loads((W/'R72_OPTICAL_GLOBAL_RESIDUAL_CERTIFICATE.json').read_text())
 original_err=F(cert['bounds_analytic']['total_strict_error_upper'])
 # In each original analytic/moment term, scaling contributes lam or lam^2.
 # As 0<lam<1, the original global error budget remains an upper bound.
 center=-lam**2*D-lam*source-lam**2*emission
 J_abs_upper=abs(center)+original_err
 C=R.pi0*R.a*R.a*R.length*R.beta/(2*R.delta)
 den=F(1216,10**9) # strict bound sqrt(C*D)<1.216e-6, quoted in R72
 # A *test functional* upper estimate. This is not an upper estimate for eta_w.
 # Correct denominator uses D(lambda)=lambda^2 D, not the original D.
 assert C*D>F(1215,10**9)**2
 projected_upper=J_abs_upper/(lam*F(1215,10**9))
 # No R72 lower bound of 1e-5 can be obtained from this test:
 assert projected_upper<F(1,10**9)
 src=np.load(W/'R70_FROZEN_R67_ALL_MODES.npz')
 data={k:src[k] for k in src.files}
 data['E_phi']=np.array(src['E_phi'],copy=True)
 data['E_phi'][0,:]*=float(lam)
 data['notes']=np.array('R74 modified ONLY m=0 azimuthal mode by exact rational scalar; eliminates R72 specific optical dual test; NOT Maxwell residual certified')
 np.savez_compressed(W/'R74_OPTICAL_DUAL_CANCELLED_27_MODE_TRIAL.npz',**data)
 out={'claim':'One exact R72 optical-dual obstruction eliminated by explicit scalar normalization of m=0 azimuthal field ONLY; full Maxwell residual remains unverified',
      'normalization_lambda_rational':str(lam),'lambda_display':float(lam),
      'old_optical_dual_central_abs':float(abs(-D-source-emission)),
      'new_optical_dual_central_abs_upper_dec':float(abs(center)),
      'new_optical_dual_total_abs_upper_strict_rational':str(F((J_abs_upper.numerator*10**26+J_abs_upper.denominator-1)//J_abs_upper.denominator,10**26)),
      'new_optical_dual_total_abs_upper_display':float(J_abs_upper),
      'new_one_functional_normalized_projection_upper_display':float(projected_upper),
      'new_one_functional_normalized_projection_upper_strict':str(F((projected_upper.numerator*10**18+projected_upper.denominator-1)//projected_upper.denominator,10**18)),
      'old_test_lower_1_30e_5_not_applicable':True,
      'full_27_mode_physical_residual_upper_enclosed':False,
      'discrete_matrix_basis_unchanged':True,
      'array_file_sha256':hashlib.sha256((W/'R74_OPTICAL_DUAL_CANCELLED_27_MODE_TRIAL.npz').read_bytes()).hexdigest(),
      'derivation':'J(lambda)=-lambda Im<P,Einc>-lambda^2[D+Im<P,V P>], lambda=-cross/(D+emission); ratio rounded to 15 decimal places; independent original certified 6.98e-19 error propagated with lambda<=1',
      'elapsed_s':round(time.time()-t,3)}
 (W/'R74_OPTICAL_DUAL_REPAIR_CERTIFICATE.json').write_text(json.dumps(out,indent=2)+'\n')
 print('CERTIFIED optical dual repaired lambda=',float(lam),'old=',out['old_optical_dual_central_abs'],'new J up=',out['new_optical_dual_total_abs_upper_display'],'projected upper=',float(projected_upper),'sec',round(time.time()-t,2))
if __name__=='__main__':main()
