"""Fast exact-decision and file-integrity verifier, not a full solver replay.
Run from the unpacked R106 archive. All 3 calculation scripts can be replayed separately.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,sys,fitz
sys.set_int_max_str_digits(0)
BASE=Path(__file__).resolve().parents[2]; A=BASE/'R106_AUDIT';R=A/'results'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
L=json.loads((R/'R106_FULL_EXACT_WITNESS_INTERVALS.json').read_text());U=json.loads((R/'R106_DIRECT_INCIDENT_NORM_CERTIFICATE.json').read_text());O=json.loads((R/'R106_OPTICAL_FINITE_MODEL_CERTIFICATE.json').read_text())
assert L['legacy_direct_fraction_crosschecks']==3
for rec,u,cap in zip(L['records'],U['records'],['8.09584','8.03911','8.02285']):
 assert rec['file']==u['file'] and rec['sha256']==u['sha256']
 p=next(x for x in BASE.rglob(rec['file']) if x.is_file());assert sha(p)==rec['sha256']
 assert [row['m'] for row in rec['rows']]==list(range(2,7))
 for row in rec['rows']:
  re=list(map(F,row['real_numerator_interval']));im=list(map(F,row['imag_numerator_interval']));d=list(map(F,row['denominator_interval']));
  minabs=lambda q: F(0) if q[0]<=0<=q[1] else min(map(abs,q))
  lo=minabs(re)**2+minabs(im)**2;assert lo==F(row['norm_numerator_squared_interval'][0]);assert F(row['nanoV_lower'],10**9)**2<=lo/d[1]
 ss=2*sum(row['nanoV_lower']**2 for row in rec['rows']);assert ss==rec['signed_square_sum_nanoV2'] and ss>(1000*rec['global_strict_lower_microV'])**2 and ss>13000**2
 J3=F(u['J3_upper_exact']);J5=F(u['J5_upper_exact']);d=F(u['incident_defect_upper_exact']);pol=F(u['weighted_polarization_upper_exact']);
 assert d*d>1+4*J3-2*(F(u['overlap_real_exact_Taylor'])-F(u['overlap_error_upper_exact']))
 assert pol*pol>J5/(1+F(3,100)**2)
 assert F(u['eta_upper_exact'])==d+18*pol<F(cap)
M=O['B_norm_upper'];V=O['V_norm_upper'];n=O['continuum_degree_min_for_13uV'];ns=O['degree_with_margin']
assert F(V)>max(F(O[k]) for k in ('transverse_low_upper','transverse_high_upper','longitudinal_upper'))
assert F(M)>1001+F(O['beta'])/F(O['delta'])*V
assert 2*10**6*(M-1)**n<13*(M+1)**n and 2*10**6*(M-1)**(n-1)>=13*(M+1)**(n-1)
assert 2*10**6*(M-1)**ns<7*(M+1)**ns
assert F(O['bulk_transmission_lower_exact'])>F('0.9955978')
pdf=A/'manuscript/QLENS_R106_20261127_CUMULATIVE.pdf';P=json.loads((R/'R106_PDF_PRESERVATION.json').read_text());assert sha(pdf)==P['cumulative_sha256']
with fitz.open(pdf) as p:assert len(p)==531
lines=(A/'R106_SHA256_MANIFEST.tsv').read_text().splitlines()[1:]
for line in lines:
 h,name=line.split('\t');assert sha(BASE.parent/name)==h,name
print('PASS',len(lines),'SHA-256, 15 witness intervals, 3 actual field caps, optical integer power comparisons, 531-page PDF')
