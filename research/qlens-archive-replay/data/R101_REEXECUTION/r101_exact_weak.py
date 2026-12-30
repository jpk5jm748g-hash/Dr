#!/usr/bin/env python3
"""Exact-Fraction original-continuum Maxwell weak audit on a NEW R101 20x16 array.
No Green quadrature is involved. Single positive Fourier mode already gives a
valid full-domain lower bound without using any reflected negative mode.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import sys,hashlib,json,math,time
from fractions import Fraction as F
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent/'QLENS_R94_20261107'
sys.path[:0]=[str(ROOT/'R90_EXTENSION'),str(ROOT/'R87_EXTENSION'),str(ROOT/'R94_EXTENSION')]
import r90_exact_divfree_multi as w
from r87_exact_two_arrays import cardinal_moments,pi_iv
from r94_two_witness_exact_lite import calc
CARD=ROOT/'R93_EXTENSION/R93_FROZEN_20x16_CARDINAL_BINARY64.npz'
ARRAYS=[HERE/'R101_REDUCED_BASIS_26MODE_20x16_NONORIGINAL.npz',
        HERE.parent/'REBUILT_NONORIGINAL/R100_LIKE_WEAK_26MODE_FROM_R94_NONORIGINAL.npz']
CASES=[(2,'R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz')]

def strict_floor_micro(sq):
    if sq<=0:return 0
    y=sq*10**12
    floor=math.isqrt(y.numerator//y.denominator)
    return max(0,floor-1)

def certify():
    t0=time.monotonic()
    c=np.load(CARD,allow_pickle=False)
    mr=cardinal_moments(c['rcard_c'],c['rcard_x'],F(1,40),F(0),F(1),range(2,55))
    mz=cardinal_moments(c['zcard_c'],c['zcard_x'],F(1,200),F(-1),F(1),range(0,21))
    pi=pi_iv();kfac=F(60_000_000_000,299_792_458)
    k2=(kfac*kfac*pi[0]*pi[0],kfac*kfac*pi[1]*pi[1]);out=[]
    for fn in ARRAYS:
        dat=np.load(fn,allow_pickle=False)
        assert np.array_equal(dat['m_orders'],np.arange(-12,14))
        assert all(dat[key].shape==(26,20,16) for key in ('E_r','E_phi','E_z'))
        parities=all(np.array_equal(dat[field][12-s],(sgn*dat[field][12+s]))
                     for s in range(1,13) for field,sgn in [('E_r',-1),('E_phi',1),('E_z',-1)])
        assert parities
        tests=[];sum_lower_micro2=0;max_lower=0
        for s,source in CASES:
            p=w.exact_test(w.WITNESSES[source])
            # The first is an inherited witness; second x^2P is independent of the
            # R100-like fit's 3 trained constraints (P,xP,d_yP).
            for label,P in [('base_P',p),('heldout_x2P',w.poly_x(w.poly_x(p)))]:
                re,im,D,sqlo,squp=calc(dat,mr,mz,s,P,k2)
                qlo=sqlo/D[1];qhi=squp/D[0]
                # For the original unnormalised test N, the strict lower follows
                # from N^2/D > threshold^2, no numeric sqrt required.
                micro=strict_floor_micro(qlo)
                strict=F(micro,10**6)
                assert qlo>strict*strict
                rec={'m':s,'test':label,'single_mode_lower_V_m':str(strict),
                     'global_target_fails_by_this_one_mode':bool(qlo>F(13,10**6)**2),
                     'integer_microV_lower_certified_by_exact_fraction':bool(qlo>strict*strict),
                     'sample_decimal_interval_V_m':[float(qlo)**.5,float(qhi)**.5]}
                tests.append(rec)
                if label=='heldout_x2P':
                    sum_lower_micro2+=micro*micro
                    max_lower=max(max_lower,micro)
                print(fn.name,'mode',s,label,'>',micro,'µV/m',flush=True)
        bound_micro=max(0,math.isqrt(sum_lower_micro2)-1)
        result={'file':fn.name,'file_sha256':hashlib.sha256(fn.read_bytes()).hexdigest(),
            'original_R100':False,'frozen_cardinal_sha256':hashlib.sha256(CARD.read_bytes()).hexdigest(),
            'signed_modes_26_and_parity_exact':True,
            'independent_positive_m2_through_m6_test_squared_sum_lower_integer_microV2':sum_lower_micro2,
            'strict_full_domain_eta_lower_from_positive_modes_only_V_m':str(F(bound_micro,10**6)),
            'strict_global_failure_of_13_microV_by_positive_modes_only':bool(sum_lower_micro2>13**2),
            'any_single_mode_failure':any(z['global_target_fails_by_this_one_mode'] for z in tests),
            'original_outgoing_Maxwell_B_was_numerically_executed':False,
            'global_upper_bound_certified':False,'tests':tests}
        out.append(result)
        print('sum positive-only lower µV/m >',bound_micro,'threshold 13; global rejection',result['strict_global_failure_of_13_microV_by_positive_modes_only'],flush=True)
    result={'method':'Exact Fraction binary64 spline integral + divergence-free 3D Maxwell weak tests',
        'source':'Archived R90/R94 weak identity, exact pi interval; no quadrature sampling',
        'time_seconds':time.monotonic()-t0,'arrays':out}
    (HERE/'R101_EXACT_CONTINUUM_WEAK_CERTIFICATE.json').write_text(json.dumps(result,indent=2)+'\n')
    assert all(d['strict_global_failure_of_13_microV_by_positive_modes_only'] for d in out)
    print('PASS TWO NEW ARRAYS RIGOROUSLY FAIL FULL-DOMAIN TARGET',result['time_seconds'])
if __name__=='__main__':certify()
