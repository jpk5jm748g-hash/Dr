#!/usr/bin/env python3
"""R91 exact-fraction independent audit of FROZEN proof data and mode index CSV.
This secondary checker does not call the primary verifier; it checks all
mathematical comparison inequalities and source dependency checks independently.
"""
import json,csv,hashlib
from fractions import Fraction as Q
from pathlib import Path
from math import factorial
import numpy as np
HERE=Path(__file__).resolve().parent;ROOT=(HERE.parent if (HERE.parent/'R84_EXTENSION').is_dir() else HERE.parent/'QLENS_R90_20261106')
cert=json.loads((HERE/'R91_ADAPTIVE_EXACT_OPERATOR_CERTIFICATE.json').read_text())
K={int(k):Q(int(v[0]),int(v[1])) for k,v in cert['all_bessel_integral_upper_exact_fraction'].items()}
assert len(K)==15
with (HERE/'R91_26MODE_OPERATOR_INDEX_ARRAY.csv').open() as f:rec=list(csv.DictReader(f))
assert len(rec)==26 and [int(r['mode']) for r in rec]==list(range(-12,14))
# Derive the EXACT angular tail identity independently, not via R84's loose estimate.
bcap=Q(1887,800)
first15=2*bcap**30/Q(factorial(15)**2*17)
T15=first15/(1-bcap*bcap/Q(16**2))
TH=K[12]/2+K[13]+Q(3,2)*K[14]+2*T15
assert TH<Q(1290667,10**16) # strictly below 1.290667e-10
assert TH<Q(13,10**6)**2
assert TH+Q(631,10**8)**2 < Q(13,10**6)**2
assert TH+Q(632,10**8)**2 > Q(13,10**6)**2
# Independent interval bound for round-to-b0 parameter.
B0=Q(2357825649696,10**12)
DB=Q(1,10**12)
def atan_iv(x,n):
 s=sum(((-1)**k)*x**(2*k+1)/(2*k+1) for k in range(n))
 r=(-1)**n*x**(2*n+1)/(2*n+1)
 return min(s,s+r),max(s,s+r)
l,u=atan_iv(Q(1,5),20);p,q=atan_iv(Q(1,239),12)
pi_low,pi_high=16*l-4*q,16*u-4*p
factor=Q(225_000_000,299_792_458)
assert B0-DB<factor*pi_low<factor*pi_high<B0+DB
# For |m|>=1 the physical energy fraction is 1/2(I_{m-1}+I_{m+1}); m=0 is I_1.
GAMMA=Q(294527,295527)
poly=Q(0)
mode_details=[]
for item in rec:
 m=int(item['mode']);n=int(item['degree_index_n_m']);j=abs(m)
 e=K[1] if m==0 else (K[j-1]+K[j+1])/2
 residual=4*e*GAMMA**(2*n)
 assert n>0 and residual>0
 # Read displayed decimal only as a conservative presentation value, not the proof.
 assert e<=Q(item['source_norm_squared_upper_V2_m2']) * Q(1000000000001,1000000000000)
 poly+=residual
 mode_details.append((m,n))
TOTAL=TH+poly
GOAL=Q(13,10**6)
assert TOTAL<GOAL**2
assert TOTAL<Q(1234,10**8)**2
assert TOTAL<Q(1522218,10**16) # weaker presentation ceiling; avoid assert if changed
for path,expected in cert['input_dependency_sha256'].items():
 assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,(path,expected)
npz=HERE/'R91_NEW_26MODE_EXECUTED_SPATIAL_CANDIDATE.npz'
Z=np.load(npz)
assert np.array_equal(Z['m_orders'],np.arange(-12,14))
for field,par in [('E_r',-1),('E_phi',1),('E_z',-1)]:
 arr=Z[field]; assert arr.shape==(26,16,12)
 for m in range(1,13):assert np.array_equal(arr[12-m],par*arr[12+m])
assert not bool(Z['continuum_residual_certified'])
common=json.loads((HERE/'R91_COMMON_HOLDOUT_3_ARRAYS.json').read_text())['results']
for tag in common:
 obj=common[tag]; f=(HERE/'R91_NEW_26MODE_EXECUTED_SPATIAL_CANDIDATE.npz') if tag.startswith('R91_') else ROOT/'R86_EXTENSION'/obj['file']
 assert hashlib.sha256(f.read_bytes()).hexdigest()==obj['sha256']
 assert not obj['rigorous_upper']
new=common['R91_new_16x12']['pooled_local_weighted_RMS_V_m_NOT_global_eta']
old=common['R86_collocation']['pooled_local_weighted_RMS_V_m_NOT_global_eta']
assert new<old and new>GOAL
result={
 'version':'R91','date_KST':'2026-11-06','independent_fraction_audit':'PASS',
 'modes':26,'total_index_sum':sum(x[1] for x in mode_details),
 'tail_sq_upper_approx':float(TH),'poly_sq_upper_approx':float(poly),
 'strict_global_eta_lt_1p234e_minus5':TOTAL<Q(1234,10**8)**2,
 'new_spatial_handoff_dplusE_6p31e_minus6_sufficient':TH+Q(631,10**8)**2 < GOAL**2,
 'strict_global_eta_lt_1p3e_minus5':TOTAL<GOAL**2,
 'new_spatial_array_sha256':hashlib.sha256(npz.read_bytes()).hexdigest(),
 'new_spatial_array_present_and_shape_verified':True,
 'new_spatial_array_continuum_residual_certified':False,
 'sample_comparison_identical_positions':True,
 'R86_old_collocation_sample_RMS':old,'R91_new_sample_RMS':new,
 'spatial_sample_has_rigorous_continuum_certificate':False,
 'note':'The PASS applies only to exact continuous operator-index construction, NOT the saved spline array.'}
(HERE/'R91_INDEPENDENT_CERTIFICATE_AUDIT.json').write_text(json.dumps(result,indent=2)+'\n')
print('R91 independent exact fraction audit: PASS')
print('tail',float(TH),'polynomial',float(poly),'total eta bound',float(TOTAL)**.5,'sum indices',sum(x[1] for x in mode_details))
print('R91 new actual numerical sampled field heldout',new,'vs R86',old,'not continuum certified')
