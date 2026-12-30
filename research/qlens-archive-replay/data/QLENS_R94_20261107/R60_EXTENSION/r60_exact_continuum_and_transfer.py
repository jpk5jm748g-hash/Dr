#!/usr/bin/env python3
"""Q-LENS R60: exact local verifier for stronger outgoing Maxwell bounds.

Results:
 (a) the *continuous* 30-GHz curved cylinder has ||V|| < 84.048 and
     preconditioned ||B|| < 1435 (mathematical exact-operator bound only);
 (b) the 1264-cell archived R58 voxel extension has weighted residual
     eta > 0.00266997547 V/m conditional on original R54 interval certificate.

Uses binary64-exact rational arithmetic for all input samples. Does NOT
execute the continuum Chebyshev polynomial or certify numerical quadrature
on the actual graded-cylinder domain.
"""
from __future__ import annotations
from fractions import Fraction as F
from pathlib import Path
import hashlib, json
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
A = ROOT/'R52_EXTENSION'/'R52_OPEN_COLLOCATION_Q20.npz'
B = ROOT/'R58_EXTENSION'/'R58_EXECUTED_OUTGOING_Q20_FIELD.npz'
PRIOR = ROOT/'R54_EXTENSION'/'R54_VALIDATED_INTERVAL_CERTIFICATE.json'
TRANSFER = ROOT/'R59_EXTENSION'/'R59_CERTIFIED_TRANSFER.json'

def sha256(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def f(x): return F.from_float(float(x))
def atan_partial(x,n):
    return sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n)),F(0))

# 0 < atan(x)-S_2m(x) < next term, S_(2m+1) is an upper bound.
z1=F(1,5);z2=F(1,239)
pi_lo=16*atan_partial(z1,12)-4*atan_partial(z2,5)
pi_hi=16*atan_partial(z1,13)-4*atan_partial(z2,4)
assert F(3141592,1000000) < pi_lo < pi_hi < F(3141593,1000000)
# Machin: tan(4 atan(1/5))=120/119, tan(atan(1/239))=1/239;
# difference has tangent 1 and is in (0,pi/2), so it equals pi/4.
assert F(120*239-119,119*239+120)==1

# NEW R60 pointwise kernel bound: |K_rem(x)| <= 3*k^2/(8*pi*|x|).
# Proof (in manuscript): exact radial/tangential eigenvalues and
# e^(it)(1-it)-1 = integral_0^t u e^(iu) du. No k^3 volume term needed.
frequency=30_000_000_000
c=299_792_458
k_hi=F(628754,1000)
assert 2*pi_hi*frequency/c < k_hi
r=F(25,1000); length=F(10,1000); beta=F(1,2); delta=F(3,100)
R_hi=F(16736,1000000)
assert R_hi**3 > F(3,4)*r*r*length
v_hi=1+F(3,4)*k_hi**2*R_hi**2
assert v_hi < F(84048,1000)
# sqrt[(1/delta)^2+1] < 667/20, exact square check.
scalar_hi=F(667,20)
assert scalar_hi**2>(1/delta)**2+1
B_hi=scalar_hi+beta/delta*v_hi
M=1435
assert B_hi < M
# Spectrum of H=B B* in [1,M^2] by passivity Lax-Milgram.
# sup residual <= 2 q^n where q=(M-1)/(M+1).
x=M-1;y=M+1
n_eta=8758
assert 2*pow(x,n_eta)*100000 < pow(y,n_eta)
assert 2*pow(x,n_eta-1)*100000 >= pow(y,n_eta-1)
# Far-field bound for exactly-defined Chebyshev iterate, with no executed field.
far_coeff_hi=k_hi**2*r*r*length*beta/(8*delta)
n_far=8801
far_goal=F(485,10_000_000)  # 4.85e-5
assert 2*far_coeff_hi*pow(x,n_far) < far_goal*pow(y,n_far)
assert 2*far_coeff_hi*pow(x,n_far-1) >= far_goal*pow(y,n_far-1)

# Archived R59 binary64 input and R54 certificate are unmodified.
r59cert=json.loads(TRANSFER.read_text())
for src in (A,B,PRIOR):
    assert sha256(src) == r59cert['file_sha256'][src.name], src.name
n52=np.load(A,allow_pickle=False);n58=np.load(B,allow_pickle=False)
p=n58['polarization'];q=n52['polarization'];chi=n58['chi']
assert p.shape==q.shape==(1264,3)
assert np.array_equal(chi,n52['chi'])
assert np.array_equal(n58['points'],n52['points'])
assert float(n58['voxel_size_m']) == float(F(1,400))
# Improved voxel B norm via the SAME kernel inequality.
h=F(1,400);vol=1264*h**3
rv_hi=F(168,10000)
assert F(3)*vol < 4*F(314,100)*rv_hi**3
vv_hi=1+F(3,4)*k_hi**2*rv_hi**2
wmax=F(821,50)
diagmax=F(103,3)
Bv_hi=diagmax+wmax*vv_hi
Mv=1425
assert Bv_hi<Mv
# Compress exactly by distinct binary64 chi (only 37 groups), avoiding
# any rounding of differences or weights. No approximate root is used.
groups={};wtotal=F(0)
for z,pa,qa in zip(chi,p,q):
    re=f(z.real);im=f(z.imag)
    assert im>0
    wz=(re*re+im*im)/im
    assert F(2,25)<wz<wmax
    assert re*re+im*im < diagmax**2*im**2
    wtotal+=wz
    key=(re,im)
    delta_sq=groups.get(key,F(0))
    for pv,qv in zip(pa,qa):
        dre=f(pv.real)-f(qv.real)
        dim=f(pv.imag)-f(qv.imag)
        delta_sq+=dre*dre+dim*dim
    groups[key]=delta_sq
sum_weighted=F(0)
for (re,im),d2 in groups.items():
    wz=(re*re+im*im)/im
    sum_weighted+=d2/wz
assert len(groups)==37
bound_delta=F(7,10_000_000_000) # 7e-10
assert Mv**2*sum_weighted < bound_delta**2*wtotal
prior=json.loads(PRIOR.read_text())
prior_lower=F(prior['eta_weighted_necessary_lower_V_per_m_interval'][0])
prior_down=F('0.00266997617')
assert prior_lower>prior_down
new_lower=prior_down-bound_delta
assert new_lower==F('0.00266997547')
assert new_lower>F(1,100000)
result={
 'project':'Q-LENS R60 exact continuous-kernel tightening and R58 voxel-data transfer',
 'date_KST':'2026-11-02',
 'scope':['30GHz physical curved-cylinder exact operator theorem (not executed)',
          'R58 executed Q20 piecewise-constant voxel extension (not physical curved cylinder)'],
 'source_sha256':{v.name:sha256(v) for v in [A,B,PRIOR,TRANSFER]},
 'pi_interval_from_Machin':{'lower_float':float(pi_lo),'upper_float':float(pi_hi),
                           'strict_rational_upper':'3141593/1000000'},
 'continuous_curved_cylinder':{
    'kernel_inequality':'||k^2G_k I+Hess(G_k-G_0)||_2 <= 3*k^2/(8*pi*r), r>0',
    'k_strict_upper_per_m':'628754/1000',
    'equal_volume_radius_strict_upper_m':'16736/1000000',
    'V_L2_operator_strict_upper':float(v_hi),'V_strict_rational_upper':'84.048',
    'B_L2_operator_strict_upper':float(B_hi), 'Chebyshev_M':M,
    'loss_weighted_target':'< 1e-5 V/m',
    'min_certified_polynomial_order_eta':n_eta,
    'computed_bound_eta_V_per_m':2*(float(F(x,y))**n_eta),
    'min_certified_polynomial_order_far':n_far,
    'far_field_error_strict_target_V':'4.85e-5',
    'computed_bound_far_V':2*float(far_coeff_hi)*(float(F(x,y))**n_far),
    'is_continuum_candidate_numerically_evaluated':False,
    'degree_relative_to_R58':f'{n_eta}/21971',
    'remarks':'An exact-operator finite polynomial bound; B or B* applications are not numerical computations.'},
 'voxel_r58_against_R52':{
   'V_L2_operator_strict_upper':float(vv_hi),
   'operator_B_strict_upper':float(Bv_hi),
   'B_chosen_integer_upper':Mv,
   'points':1264,'complex_components':3792,'distinct_exact_chi':len(groups),
   'sum_w_exact_rational':str(wtotal),
   'sum_dP_squared_over_w_exact_rational':str(sum_weighted),
   'sum_w_diagnostic_float':float(wtotal),
   'sum_dP_squared_over_w_diagnostic_float':float(sum_weighted),
   'delta_eta_strict_upper_V_per_m':'7e-10',
   'r54_strict_reused_lower_V_per_m':'0.00266997617',
   'r58_eta_w_new_strict_lower_V_per_m':str(float(new_lower)),
   'accepted_target_V_per_m':'1e-5',
   'status':'REJECTED for archived voxel field; curved-cylinder numerical certificate remains NOT CLOSED'},
 'exactness':'All strict comparisons done with Fraction; archived binary64 values are converted exactly. R54 certified interval is taken as a prerequisite, not recomputed.',
 'limitations':['R54 angular cubature enclosure not independently rerun in R60',
                'No continuous curved-cylinder field is numerically evaluated',
                'No 780nm finite-cylinder vector Maxwell solve or hardware measurements',
                'No 30fps quantum-camera or new-force observations']}
(HERE/'R60_EXACT_CERTIFICATE.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({
 'continuous_V_upper':float(v_hi),'continuous_B_upper':float(B_hi),
 'eta_order_n':n_eta,'far_order_n':n_far,
 'voxel_B_upper':float(Bv_hi),'voxel_eta_delta_strict_upper':'7e-10',
 'r58_eta_w_strict_lower':str(float(new_lower)),
 'source_sha256':result['source_sha256']},indent=2))
