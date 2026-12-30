#!/usr/bin/env python3
"""R59 exact-binary rational checks transferring the archived R54 optical residual
lower bound to the newly executed R58 outgoing Q20 data.
Scope: voxel-medium candidate, NOT curved continuous graded cylinder.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib, json, zipfile, math
import numpy as np
ROOT=Path(__file__).resolve().parent
DATA=Path('/mnt/data')
ROOT_PROJECT=ROOT.parent
P58FILE=(ROOT_PROJECT/'R58_EXTENSION'/'R58_EXECUTED_OUTGOING_Q20_FIELD.npz') if (ROOT_PROJECT/'R58_EXTENSION'/'R58_EXECUTED_OUTGOING_Q20_FIELD.npz').exists() else (DATA/'qlens_r58_work/R58_EXECUTED_OUTGOING_Q20_FIELD.npz')
P52FILE=(ROOT_PROJECT/'R52_EXTENSION'/'R52_OPEN_COLLOCATION_Q20.npz') if (ROOT_PROJECT/'R52_EXTENSION'/'R52_OPEN_COLLOCATION_Q20.npz').exists() else (DATA/'qlens_r58_work/repro_extract/QLENS_R58_20261101/R52_EXTENSION/R52_OPEN_COLLOCATION_Q20.npz')
PRIOR_CERT=(ROOT_PROJECT/'R54_EXTENSION'/'R54_VALIDATED_INTERVAL_CERTIFICATE.json') if (ROOT_PROJECT/'R54_EXTENSION'/'R54_VALIDATED_INTERVAL_CERTIFICATE.json').exists() else (DATA/'qlens_r54_work/R54_VALIDATED_INTERVAL_CERTIFICATE.json')
P58=np.load(P58FILE); P52=np.load(P52FILE)
p=P58['polarization'];q=P52['polarization']; chi=P58['chi'];coords=P58['points'];h=F(1,400)
assert p.shape==q.shape==(1264,3)
assert np.array_equal(chi,P52['chi']) and np.array_equal(coords,P52['points'])
def FF(x): return F.from_float(float(x))

def cmagsq(z):return FF(z.real)**2 + FF(z.imag)**2
N=0; max_delta_sq=F(0)
# Bound each difference of complex field values as exact stored binary64 rationals.
for a,b in zip(p.flat,q.flat):
    dre=FF(a.real)-FF(b.real); dim=FF(a.imag)-FF(b.imag)
    dd=dre*dre+dim*dim
    assert dd < F(1,10**22), 'component change >= 1e-11 complex modulus'
    if dd>max_delta_sq:max_delta_sq=dd
    N+=1
assert N==3792
# All w are EXACT expressions of archived binary64 complex chi.
w_lower_sum_milli=0
wmax=F(821,50) #16.42
wmin=F(2,25) #0.08
for z in chi:
    re=FF(z.real);im=FF(z.imag)
    assert im>0
    w=(re*re+im*im)/im
    assert w>wmin and w<wmax
    # This is enough for the constitutive diagonal term even when treating archived
    # floating-point chi as exact numbers (not exact symbolic Drude coefficients).
    assert re*re+im*im < F(103,3)**2 * im*im
    # Individually certified floor 1e-3; sum of floors lower-bounds total.
    lower=(w.numerator*1000)//w.denominator
    assert F(lower,1000)<=w
    w_lower_sum_milli+=lower
assert w_lower_sum_milli>10000000 #sum w > 10000
# Schur-rearrangement bound for union of 1264 h^3 cubes.
V=1264*h**3; k_up=F(62901,100); R_up=F(168,10000);pi_low=F(314,100)
pi_up=F(31416,10000)
assert 2*pi_up*30_000_000_000/299_792_458 < k_up
assert 3*V < 4*pi_low*R_up**3 #ball radius strictly less than R_up
Vop_upper=1+F(3,4)*k_up*k_up*R_up*R_up + k_up**3*V/(12*pi_low)
Bop_upper=F(100,3)+1+wmax*Vop_upper
assert Bop_upper<3600
# normalized weighted input difference, from crude exact-rational data bounds:
# (sum_j h^3 sum_alpha |dp|^2/w_j) / (h^3 sum_j w_j)
weighted_delta_norm_sq_upper=F(3792,10**22)/wmin/F(10000)
# goal delta eta < 8.0e-8, no floating-point needed for the comparison.
eta_delta_sq_upper=3600**2*weighted_delta_norm_sq_upper
assert eta_delta_sq_upper < F(8,10**8)**2
# old interval lower, take only the safely rounded-down rational 0.0026699.
prior=json.loads(PRIOR_CERT.read_text())
assert F(prior['eta_weighted_necessary_lower_V_per_m_interval'][0])>F(26699,10000000)
r54_strict_prior_lower=F(26699,10000000)  # 0.0026699
new_eta_certified_lower=r54_strict_prior_lower-F(8,10**8)
assert new_eta_certified_lower > F(26698,10000000) #0.0026698
# interface z-normal, unaltered material susceptibility on both sides.
i,j=1109,1110
assert chi[i]==chi[j]
assert all(abs(float(t))<1e-15 for t in (coords[i][:2]-coords[j][:2]))
assert abs(abs(coords[i][2]-coords[j][2])-.0025)<1e-15
num=sum(((FF(p[i,c].real)-FF(p[j,c].real))**2+
         (FF(p[i,c].imag)-FF(p[j,c].imag))**2) for c in [0,1])
den=cmagsq(chi[i])
assert num > 4*F(728,1000)**2*den # half tangential jump >0.728
# Summarize upper bound of implied 1e-5 target from new actual data.
relnorm=np.linalg.norm((p-q).ravel())/np.linalg.norm(q.ravel())
wfloat=np.abs(chi)**2/np.imag(chi)
actual_delta=3600*np.sqrt(np.sum(np.sum(np.abs(p-q)**2,axis=1)/wfloat)/np.sum(wfloat))
face_lower_value=(np.linalg.norm((p[i,:2]-p[j,:2])/chi[i])/2)
sha=lambda path:hashlib.sha256(path.read_bytes()).hexdigest()
result={
'project':'QLENS R59 exact-local certificate for R58 outgoing Q20 arrays',
'file_sha256':{P58FILE.name:sha(P58FILE),P52FILE.name:sha(P52FILE),PRIOR_CERT.name:sha(PRIOR_CERT)},
'voxel_model':'exact archived float64 values interpreted as rationals, piecewise constant in 1264 h=2.5mm cubes',
'points':1264,'complex_components':3792,
'exact_component_change_less_than':'1e-11 complex modulus for every component',
'observed_max_component_change':float(math.sqrt(float(max_delta_sq))),
'exact_weight_range':'0.08 < w_j < 16.42',
'weight_sum_certified_lower':w_lower_sum_milli/1000,
'exact_V_operator_upper':float(Vop_upper),
'exact_B_operator_upper':float(Bop_upper),
'B_operator_bound_note':'for voxel medium: norm(w/chi) < 103/3 and norm(sqrt(w) V sqrt(w)) < wmax*Vup; no floating Drude equality assumed',
'eta_change_upper_rational':'< 8.0e-8 V/m',
'eta_change_actual_float_diagnostic':float(actual_delta),
'antecedent_R54_lower':'eta_w(R52) > 0.0026699 V/m (strict previous interval cert for same voxel surrogate)',
'new_R58_eta_strict_lower':'eta_w(R58) > 0.00266982 V/m',
'gap_to_original_target_factor_greater_than':266,
'interface_pair_indices':[i,j],
'interface_tangential_E_jump_V_per_m':float(face_lower_value*2),
'interface_residual_Linf_strict_lower':'0.728 V/m',
'conclusion':'R58 updated computed Q20 piecewise-constant voxel candidate fails original 1e-5 V/m weighted continuum constitutive residual for the same archived voxel medium; does not rule out smooth corrected fields or exact continuous physical-cylinder solution.',
'rigor':'all new threshold comparisons evaluated in Python Fraction on exact binary64 archived inputs; result depends on R54 interval-validated lower bound.'}
(ROOT/'R59_CERTIFIED_TRANSFER.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(result,indent=2))
