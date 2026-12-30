#!/usr/bin/env python3
"""Independent R100-like three-witness 26-mode numerical reconstruction.

This is NOT the missing original R100 binary64 field. It starts from the
verified R94 field, because the original R98 coefficient field is missing.
The three constraints per mode come from the archived R90 Maxwell weak test.
All output files are explicitly marked REBUILT_NONORIGINAL.
"""
from pathlib import Path
import sys, hashlib, json, os
sys.dont_write_bytecode=True
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parents[1]/'QLENS_R94_20261107'
sys.path.insert(0,str(ROOT/'R94_EXTENSION'))
sys.path.insert(0,str(ROOT/'R90_EXTENSION'))
sys.path.insert(0,str(ROOT/'R87_EXTENSION'))
from r94_two_witness_projection import row
import r90_exact_divfree_multi as t
from r87_exact_two_arrays import cardinal_moments
SRC=ROOT/'QLENS_R94_EXECUTED_TWO_WITNESS_26MODE_ARRAY.npz'
CARD=ROOT/'R93_EXTENSION/R93_FROZEN_20x16_CARDINAL_BINARY64.npz'
GRAM=ROOT/'R93_EXTENSION/R93_20x16_DYADIC_GRAM_2POW64.npz'
HERE=Path(__file__).parent
OUT=HERE/'R100_LIKE_WEAK_26MODE_FROM_R94_NONORIGINAL.npz'
AUDIT=HERE/'R100_LIKE_WEAK_26MODE_REPLAY.json'


def main():
    source=np.load(SRC,allow_pickle=False)
    cf=np.load(CARD,allow_pickle=False)
    g=np.load(GRAM,allow_pickle=False)
    assert np.array_equal(source['m_orders'],np.arange(-12,14))
    mr=cardinal_moments(cf['rcard_c'],cf['rcard_x'],F(1,40),F(0),F(1),range(2,55))
    mz=cardinal_moments(cf['zcard_c'],cf['zcard_x'],F(1,200),F(-1),F(1),range(0,21))
    rr=g['radial_gram_scaled'].astype(float)/2**int(g['exponent'])
    zz=g['axial_gram_scaled'].astype(float)/2**int(g['exponent'])
    # Known positive Gram of the frozen 20x16 cardinal basis with explicit
    # stabilizer; scaled to avoid convention-dependent physical volume units.
    m=np.kron(rr,zz)
    m=m/np.max(np.diag(m))
    m+=1e-7*np.eye(m.shape[0])
    chol=cho_factor(m,lower=True,check_finite=True)
    d={key:source[key].copy() for key in ('E_r','E_phi','E_z')}
    entries=[]
    for s in range(2,7):
        which='R86_EXECUTED_26MODE_FULL_VECTOR_SCATTERING.npz' if s in (2,3) else 'R86_26MODE_WEIGHTED_LEAST_SQUARES_NUMERIC.npz'
        p=t.exact_test(t.WITNESSES[which])
        tests=[p,t.poly_x(p),t.poly_dy(p)]
        H=np.stack([row(s,q,mr,mz) for q in tests])
        old=np.concatenate([d['E_r'][12+s].reshape(-1),d['E_phi'][12+s].reshape(-1)])
        hh=H/np.max(np.abs(H))
        left=cho_solve(chol,hh[:,:320].conj().T)
        right=cho_solve(chol,hh[:,320:].conj().T)
        lhs=np.vstack((left,right)) # 640x3
        b=hh@old
        a=hh@lhs
        step=lhs@np.linalg.solve(a,b)
        updated=old-step
        residual=hh@updated
        d['E_r'][12+s]=updated[:320].reshape(20,16)
        d['E_phi'][12+s]=updated[320:].reshape(20,16)
        for field,sign in [('E_r',-1),('E_phi',1),('E_z',-1)]:
            d[field][12-s]=sign*d[field][12+s]
        # Heldout, not used in the fit.
        heldout=row(s,t.poly_x(t.poly_x(p)),mr,mz)
        entries.append({'s':s,'three_weak_numerators_after_abs':(np.abs(H@updated)).tolist(),
                        'heldout_weak_numerator_abs':float(abs(heldout@updated)),
                        'max_coeff_update':float(np.max(np.abs(step))),
                        'max_float_scaled_equation_residual':float(max(abs(residual))),
                        'gram_condition':float(np.linalg.cond(a))})
        print('s=',s,'target=',max(abs(H@updated)), 'heldout=',abs(heldout@updated),flush=True)
    np.savez_compressed(OUT,m_orders=source['m_orders'],E_r=d['E_r'],E_phi=d['E_phi'],E_z=d['E_z'],
        radius_nodes_m=source['radius_nodes_m'],z_nodes_m=source['z_nodes_m'],
        source_R94_sha256=np.array(hashlib.sha256(SRC.read_bytes()).hexdigest()),
        is_original_R100=np.array(False),is_continuum_upper_certified=np.array(False),
        provenance=np.array('New reconstruction from R94; R98 source unavailable; not byte-identical to lost R100'))
    obj={'reconstruction_not_original':True,'source':str(SRC.relative_to(ROOT)),
         'input_sha256':hashlib.sha256(SRC.read_bytes()).hexdigest(),
         'output_sha256':hashlib.sha256(OUT.read_bytes()).hexdigest(),
         'status':'30 floating weak constraints evaluated, no global Maxwell upper certification',
         'modes':entries}
    AUDIT.write_text(json.dumps(obj,indent=2,ensure_ascii=False)+'\n')
    return OUT
if __name__=='__main__':main()
