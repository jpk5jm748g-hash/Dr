#!/usr/bin/env python3
"""Verify the frozen R101 recovery archive, not a claim of original R100 bytes.
Uses SHA-256, PDFs, NPZ shapes and provenance, previously exact-rational
replayed witness results. For a fresh deep proof replay use run_all_r101.py.
"""
from pathlib import Path
import hashlib,json,sys,math
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
MANIFEST=ROOT/'R101_SHA256_MANIFEST.tsv'

def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for chunk in iter(lambda:f.read(2**20),b''):h.update(chunk)
    return h.hexdigest()

def main():
    checks=0
    assert MANIFEST.is_file()
    for line in MANIFEST.read_text().splitlines():
        if not line.strip() or line.startswith('#'):continue
        digest,relative=line.split('\t',1)
        file=ROOT/relative
        assert file.is_file(),file
        assert sha(file)==digest,('mismatch',relative)
        checks+=1
    R94=ROOT/'QLENS_R94_20261107'
    assert R94.exists()
    fields=[HERE/'R101_R95_STYLE_CHEB_26MODE_12x8_NONORIGINAL.npz',
            HERE/'R101_REDUCED_BASIS_26MODE_20x16_NONORIGINAL.npz']
    for file,shape in zip(fields,[(26,12,8),(26,20,16)]):
        with np.load(file,allow_pickle=False) as a:
            assert np.array_equal(a['m_orders'],np.arange(-12,14))
            assert not bool(a['certified_continuum_maxwell_upper'])
            for f in ['E_r','E_phi','E_z']:
                assert a[f].shape==shape and np.isfinite(a[f]).all()
            for s in range(1,13):
                for f,sign in [('E_r',-1),('E_phi',1),('E_z',-1)]:
                    assert np.array_equal(a[f][12-s],sign*a[f][12+s])
    cert=json.loads((HERE/'R101_EXACT_CONTINUUM_WEAK_CERTIFICATE.json').read_text())
    exact_vals=[]
    for a in cert['arrays']:
        src=(HERE/a['file']) if (HERE/a['file']).exists() else (ROOT/'REBUILT_NONORIGINAL'/a['file'])
        assert sha(src)==a['file_sha256']
        assert a['strict_global_failure_of_13_microV_by_positive_modes_only']
        lim=a['tests'][-1]
        assert lim['test']=='heldout_x2P'
        assert lim['global_target_fails_by_this_one_mode']
        assert lim['integer_microV_lower_certified_by_exact_fraction']
        exact_vals.append((a['file'],lim['single_mode_lower_V_m']))
    gram=json.loads((HERE/'R101_EXACT_CONTINUUM_GRAM_CERTIFICATE.json').read_text())
    assert gram['rounded_gram_verified_from_polynomial_integrals']
    assert len(gram['results'])==2
    for a in gram['results']:
        src=(HERE/a['source_file']) if (HERE/a['source_file']).exists() else (ROOT/'REBUILT_NONORIGINAL'/a['source_file'])
        assert sha(src)==a['sha256'] and a['Qnorm_upper_squared_exact_bound_satisfied']
    reduced=json.loads((HERE/'R101_REDUCED_BASIS_AUDIT.json').read_text())
    assert reduced['train_count']==55 and reduced['heldout_count']==45
    assert reduced['max_numerical_linearity_error_at_independent_points']<1e-12
    v3=np.load(HERE/'R101_3D_E_H_D_B_POLARIZATION_POYNTING_NONORIGINAL.npz',allow_pickle=False)
    E=v3['E_cyl_V_per_m']; H=v3['H_cyl_A_per_m']
    B=v3['B_cyl_T'];D=v3['D_cyl_C_per_m2'];P=v3['polarization_SI_C_per_m2']
    assert E.shape==(20,64,16,3)
    assert H.shape==E.shape and B.shape==E.shape and D.shape==E.shape
    assert np.max(abs(D-v3['epsilon0_SI_approx']*E-P))<1e-16
    assert np.max(abs(B-v3['mu0_SI_approx']*H))<1e-14
    ext=np.load(HERE/'R101_EXTERIOR_3D_E_NONORIGINAL.npz',allow_pickle=False)
    assert ext['E_total_cyl_V_per_m'].shape==(2,64,16,3)
    assert np.max(abs(ext['E_total_cyl_V_per_m']-ext['E_scattered_cyl_V_per_m']-ext['E_incident_cyl_V_per_m']))<1e-14
    ch=json.loads((HERE/'R101_R95_STYLE_CHEB_AUDIT.json').read_text())
    assert ch['max_discrete_relative_residual']<1e-11
    assert ch['max_relative_direct_solve_difference']<1e-10
    rad=json.loads((HERE/'R101_RADIATIVE_NUMERICAL_AUDIT.json').read_text())
    assert rad['Fourier_Bessel_cartesian_direct_1024phi_comparison_abs']<1e-12
    assert all(item['radiative_quadratic_numeric']>0 for item in rad['quadrature_results'])
    try:
        import fitz
        current=ROOT/'MANUSCRIPT/QLENS_R101_20261123_CUMULATIVE.pdf'
        old=ROOT/'MANUSCRIPT/QLENS_R100_20261115_CUMULATIVE.pdf'
        with fitz.open(current) as doc,fitz.open(old) as prev:
            assert len(doc)==512 and len(prev)==509
            assert all(abs(p.rect.width-595.276)<1 and abs(p.rect.height-841.89)<1 for p in doc)
            for i in [0,108,250,508]: assert doc[i].get_text()==prev[i].get_text()
    except ImportError:
        pass
    print('R101 FROZEN RELEASE PASS:',checks,'individual SHA-256 files; 26 modes; exact witness values:',exact_vals)
    print('R101 ORIGINAL R100 SOURCE ZIP RESTORED: FALSE')
    print('R101 CONTINUUM RESIDUAL TARGET ACHIEVED: FALSE')
if __name__=='__main__':main()
