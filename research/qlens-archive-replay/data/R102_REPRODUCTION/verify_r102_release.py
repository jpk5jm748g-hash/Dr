#!/usr/bin/env python3
"""Frozen R102 release-integrity and certification-scope validator."""
from pathlib import Path
import sys,csv,hashlib,json,zipfile
import numpy as np
import fitz
ROOT=Path(__file__).resolve().parents[1];R102=ROOT/'R102_REPRODUCTION';OUT=R102/'results'
manifest=R102/'R102_SHA256_MANIFEST.tsv'
hashes={}
with manifest.open() as fi:
 reader=csv.DictReader(fi,delimiter='\t')
 for r in reader:hashes[r['relative_path']]=(r['sha256'],int(r['size_bytes']))
for rel,(digest,size) in hashes.items():
 p=ROOT/rel
 assert p.is_file() and p.stat().st_size==size,rel
 assert hashlib.sha256(p.read_bytes()).hexdigest()==digest,rel
c=fitz.open(ROOT/'MANUSCRIPT/QLENS_R102_20261124_CUMULATIVE.pdf')
old=fitz.open(ROOT/'MANUSCRIPT/QLENS_R100_20261115_CUMULATIVE.pdf')
assert len(c)==515 and len(old)==509
for i in (0,108,290,490,508):assert c[i].get_text()==old[i].get_text(),i
R95=OUT/'R102_R95_5500_DISCRETE_CHEB_26MODE_20x16_RECREATED.npz'
R100=OUT/'R102_NINE_SOURCE_REDUCED_BASIS_26MODE_20x16_NONORIGINAL.npz'
for p in [R95,R100]:
 d=np.load(p,allow_pickle=False)
 assert np.array_equal(d['m_orders'],np.arange(-12,14))
 assert all(d[field].shape==(26,20,16) for field in ('E_r','E_phi','E_z'))
 assert all(np.array_equal(d[field][12-m],sgn*d[field][12+m])
   for m in range(1,13) for field,sgn in [('E_r',-1),('E_phi',1),('E_z',-1)])
new=json.loads((OUT/'R102_EXACT_WEAK_FIVE_MODE_CERTIFICATE.json').read_text())['outputs'][0]
fit=json.loads((OUT/'R102_EXACT_WEAK_NINE_SOURCE_CERTIFICATE.json').read_text())['outputs'][0]
for record,p in [(new,R95),(fit,R100)]:
 assert record['sha256']==hashlib.sha256(p.read_bytes()).hexdigest()
 assert record['global_target_ruled_out']
assert new['strict_global_eta_lower_V_m']=='1669/1000000'
assert fit['strict_global_eta_lower_V_m']=='303/1000000'
rad=json.loads((OUT/'R102_R97_EXACT_RADIATIVE_UPPER_CERTIFICATE.json').read_text())
assert rad['source_sha256']==hashlib.sha256(R95.read_bytes()).hexdigest()
assert rad['radial_r5_gram_exact_primitive_and_independent_12node_NC_equal']
assert rad['continuous_full_Maxwell_residual_upper_certified'] is False
gate=json.loads((OUT/'R102_R96_R97_EXACT_CONDITIONAL_GATES.json').read_text())
assert gate['R96_inexact_chebyshev']['squared_full_residual_bound_strictly_below_target']
assert gate['R96_inexact_chebyshev']['actual_5500_continuum_actions_verified'] is False
assert gate['global_maxwell_residual_accepted'] is False
sta=json.loads((R102/'RECOVERY_STATUS_MACHINE.json').read_text())
assert sta['R94_original_file_count_verified']==1018
assert sta['original_R100_zip_restored_identical_SHA256'] is False
print('PASS R102:',len(hashes),'SHA-256 file hashes; source R94 1018; 515-page manuscript; exact weak and radiative bounds; no false original-byte claim')
