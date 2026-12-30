"""Fast independent integrity and rational arithmetic checks. Full Gram and seven-source replay are separate scripts."""
from pathlib import Path
from fractions import Fraction as F
import csv,hashlib,json,math
import fitz
import numpy as np
BASE=Path(__file__).resolve().parents[2];R=BASE/'R105_RECONSTRUCTION';O=R/'results'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
with (R/'R105_SHA256_MANIFEST.tsv').open() as f:
 rows=list(csv.DictReader(f,delimiter='\t'))
for row in rows:
 p=BASE/row['relative_path'];assert p.is_file() and sha(p)==row['sha256'],str(p)
cert=json.loads((O/'R105_ANTIPERIODIC_MAXWELL_CERTIFICATE.json').read_text())
with (O/'R105_ANTIPERIODIC_SHELL_BOUNDS.csv').open() as f:shell=list(csv.DictReader(f))
# Independent complete set enumeration with integer comparison of q/k squared.
ratio=F(299792458,60000000000)/F(13,125)
s={i*i+j*j+k*k for i in range(1,51,2) for j in range(1,51,2) for k in range(1,51,2) if ratio**2*(i*i+j*j+k*k)<4};assert ratio**2*51**2>4
assert len(s)==len(shell)==217 and s=={int(r['s_odd_squares']) for r in shell}
for r in shell:
 l,u=F(r['q_over_k_lower']),F(r['q_over_k_upper']);q2=ratio**2*int(r['s_odd_squares']);assert 0<l and l*l<=q2<u*u
 assert max(F(r['transverse_upper']),F(r['longitudinal_upper']))==F(r['operator_upper'])<18
M=F(cert['certified_B_norm_upper']);assert M==334
for r in cert['stored_array_whole_domain_upper_bounds']:
 p=list(BASE.rglob(r['field'])); assert any(sha(x)==r['sha256'] for x in p)
 assert F(r['eta_upper_exact'])==1+M*F(r['Q_norm_upper_exact'])
Theta=F('0.000011360750');gamma=(M-1)/(M+1);r0=F(cert['stored_array_whole_domain_upper_bounds'][0]['eta_upper_exact']);n=cert['exact_continuous_min_degree_for_this_bound'];safe=cert['safe_continuous_degree'];eta=F(cert['safe_continuous_eta_upper_exact']);assert n==2521 and safe==2621
assert Theta**2+(2*gamma**n*r0)**2<F(13,10**6)**2<=Theta**2+(2*gamma**(n-1)*r0)**2
assert Theta**2+(2*gamma**safe*r0)**2<eta**2<F(13,10**6)**2
norm=json.loads((O/'R105_R98_NORMALIZATION_CERTIFICATE.json').read_text());assert norm['midpoint_factor_exact']=='799/800';assert sha(BASE/'R104_REPLAY/results/R104_R98_RAW_ACTION_s6_128_physical_midpoint_volume.npz')==norm['input_sha256']
for r in norm['rows']:
 v=F(r['published']);h=F(1,2*10**10);assert (v-h)**2<F(r['exact_squared'])<(v+h)**2
seven=json.loads((O/'R105_R100_SEVEN_DISTINCT_REPLAY.json').read_text()); assert len(set(seven['distinct_field_hashes']))==7
for r in seven['rows']:assert sha(O/r['field'])==r['field_sha256']
ref=fitz.open(BASE/'MANUSCRIPT/QLENS_R100_20261115_CUMULATIVE.pdf');idx=490
for n,expected in [(95,3),(96,3),(97,3),(98,5),(99,2),(100,3)]:
 d=R/'editable_tex'/f'R{n}';orig=fitz.open(d/f'R{n}_EDITABLE_LAYOUT.pdf');g=fitz.open(d/f'R{n}_GRAPHICS_ONLY.pdf');assert len(orig)==expected==len(g)
 for p,q in zip(orig,g):
  assert not q.get_text().strip();assert ''.join(p.get_text().split())==''.join(ref[idx].get_text().split());idx+=1
assert idx==509
latest=fitz.open(R/'manuscript/QLENS_R105_20261126_CUMULATIVE.pdf');assert len(latest)==525
assert all(p.rect.width<p.rect.height for p in latest)
print('PASS',len(rows),'manifest hashes, 217 shells, exact residual gates, 3 midpoint roundings, 7 distinct sources, 19 editable pages, 525-page cumulative')
