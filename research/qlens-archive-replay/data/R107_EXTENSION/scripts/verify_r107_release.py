"""Verify release integrity and selected exact decisions (not a full solver replay)."""
import sys,hashlib,json,csv
from fractions import Fraction as F
from pathlib import Path
sys.set_int_max_str_digits(0)
A=Path(__file__).resolve().parents[1]; B=A.parent; ROOT=B.parent; O=A/'results'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(1<<20),b''):h.update(block)
    return h.hexdigest()
with (A/'R107_SHA256_MANIFEST.tsv').open() as f:
    rows=list(csv.DictReader(f,delimiter='\t'))
for r in rows:
    assert sha(ROOT/r['path'])==r['sha256'],r['path']
assert len(list(csv.DictReader((A/'R107_EXHAUSTIVE_AUDIT_LEDGER.csv').open(encoding='utf-8-sig'))))==36
r=json.loads((O/'R107_RF_UNIFORM_CERTIFICATE.json').read_text());M=r['uniform_B_norm_strict_upper'];n=r['robust_degree'];cap=F(r['retained_residual_strict_upper_V_m']);assert F(2)*F(M-1,M+1)**n<cap
assert F(11360750,10**12)**2+4*F(333,335)**(2*r['nominal_zero_start_degree'])<F(r['nominal_total_residual_strict_upper_V_m'])**2
w=json.loads((O/'R107_RF_SPECTRAL_SPLINE_WITNESSES.json').read_text());assert w['legacy_direct_fraction_crosschecks']==3
for rec,target in zip(w['records'],(2887,1741,414)):
    assert sha(O/rec['file'])==rec['sha256']
    assert len(rec['rows'])==5
    s=0
    for row in rec['rows']:
        lo=F(row['norm_numerator_squared_interval'][0]);D=F(row['denominator_interval'][1]);n=row['nanoV_lower'];assert D>0 and F(n,10**9)**2<=lo/D;s+=n*n
    assert s==rec['signed_square_sum_nanoV2'] and s>(1000*target)**2 and rec['goal_rejected']
p=json.loads((O/'R107_20PORT_CERTIFICATE.json').read_text());assert p['rank']==16 and p['singular_values_squared_exact']==['1/5']+['1/25']*15
h=json.loads((O/'R107_HISTOGRAM_COMPILED_BENCHMARK.json').read_text());assert h['all_1792_counters_equal'] and h['dense_branch_exact'] and h['runs']==15 and h['max_s']<1/30
print('PASS:',len(rows),'manifest hashes, 36 audit entries, RF power and witness checks, ideal analyzer and archived synthetic histogram benchmark')
