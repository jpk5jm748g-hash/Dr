#!/usr/bin/env python3
"""Exact rational R41 tolerance-envelope certificate for Q-LENS Maxwell angular tails.

All decisions in this file use Fraction arithmetic, exact Machin-series enclosures
of pi, and integer factorials. Float output is diagnostic only.  No actual
plasma scattering field or continuum VIE residual is generated or claimed.
"""
import json, math
from fractions import Fraction as Q
from pathlib import Path

OUT = Path(__file__).resolve().parent

def atan_bracket(x, n=30):
    p = Q(0)
    for j in range(n):
        p += (-1)**j*x**(2*j+1)/Q(2*j+1)
    term = (-1)**n*x**(2*n+1)/Q(2*n+1)
    return min(p, p+term), max(p,p+term)

a_l,a_u=atan_bracket(Q(1,5));b_l,b_u=atan_bracket(Q(1,239))
pi_l_exact=16*a_l-4*b_u
pi_u_exact=16*a_u-4*b_l
pi_l=Q(314159265358979,10**14)
pi_u=Q(314159265358980,10**14)
assert pi_l<pi_l_exact<pi_u_exact<pi_u
c=299792458
f=30000000000
k_l=Q(2*f,c)*pi_l
k_u=Q(2*f,c)*pi_u
# Model's chosen engineering tolerances. NOT an as-built manufacturing tolerance.
amin=Q(2475,100000); amax=Q(2525,100000)
Lmin=Q(99,10000); Lmax=Q(101,10000)
betamin=Q(475,1000); betamax=Q(525,1000)
deltamin=Q(27,1000); deltamax=Q(33,1000)
alpha_min=Q(297,1000); alpha_max=Q(303,1000)
clearance_min=Q(95,10000)
residual_norm_max=Q(1,100000)
incident_E0_max=Q(1,1)
target_near=Q(1,100)
target_far=Q(1,1000)
Cmax=pi_u*amax*amax*Lmax*betamax/(2*deltamin)
xmin=k_l*alpha_max*amax
xmax=k_u*alpha_max*amax
Knear_max=Cmax/(4*pi_l*clearance_min)*(k_u*k_u+2*k_u/clearance_min+2/clearance_min**2)
Kfar_max=k_u*k_u*Cmax/(4*pi_l)

def upper_bessel_energy(n):
    return Q(2,n+2)*(xmax/Q(2))**(2*n)/(math.factorial(n)**2)

def upper_tail_squared(M):
    q=(xmax/Q(2*(M+3)))**2
    assert q<1
    return upper_bessel_energy(M)+upper_bessel_energy(M+1)+Q(2)*upper_bessel_energy(M+2)/(1-q)

def lower_bessel_component_squared(n):
    # 4 integral_0^1 t^(2n+3) [ (x_min t/2)^n/n! (1-x_max^2 t^2/(4(n+1))) ]^2 dt
    A=xmax*xmax/Q(4*(n+1))
    assert 0<A<1
    coeff=(xmin/2)**n/Q(math.factorial(n))
    return 4*coeff*coeff*(Q(1,2*n+4)-2*A/Q(2*n+6)+A*A/Q(2*n+8))

# Strict rational outward envelopes of T13 and T14 at worst-case parameter values.
T14_upper=Q(890481,10**12) # 8.90481e-7
T13_lower=Q(3,10**6) # 3e-6 (actual lower ~3.2413e-6)
assert upper_tail_squared(14)<T14_upper*T14_upper
assert lower_bessel_component_squared(13)>T13_lower*T13_lower
# M14 succeeds for EVERY allowed parameter combination given actual residual requirement.
assert Knear_max*(T14_upper*incident_E0_max+residual_norm_max)<target_near
assert Kfar_max*(T14_upper*incident_E0_max+residual_norm_max)<target_far
# M13 certificate does NOT cover the full residual allowance at an admissible corner.
assert Knear_max*(T13_lower*incident_E0_max+residual_norm_max)>target_near
# It says NOTHING about lower-bounding the true physical field error.

# Old 27-block certified nominal estimate (exact R40 enclosure), for margin calculation.
C0=Q(1,19200)*pi_u
Knear0=C0/(4*pi_l*Q(1,100))*(k_u*k_u+2*k_u/Q(1,100)+2/Q(1,100)**2)
T13_nom_upper=Q(4138158,10**12)
old_nominal_near=Knear0*(T13_nom_upper+residual_norm_max)
assert old_nominal_near<target_near

# Number of physical sampling intervals, with total order. Strict time-span check.
gates=555555
interval=Q(60,10**9)
gated_acquisition=gates*interval
exposure=Q(4,1000)
frame=Q(1,30)
assert gated_acquisition<=frame and gated_acquisition>exposure
# 8 SPAD stream assumes the R28 reference rate. 12 is NOT equal to R29's higher-rate fixture.
R28_spad_per_second=Q('0.612372741882242')*10**6
r28_tag=Q(8)*R28_spad_per_second*16
r28_12_if_same_rate=Q(12)*R28_spad_per_second*16
r29_12_alternate=Q('354890666.6666667')
assert r28_12_if_same_rate != r29_12_alternate

bounds=[]
for M in (12,13,14,15,16):
    upper=math.sqrt(float(upper_tail_squared(M)))
    bounds.append({'M':M,'modes':2*M+1,'weighted_tail_upper_diagnostic':upper,
                   'near_with_eta_upper_diagnostic_Vperm':float(Knear_max)*(upper+float(residual_norm_max))})

result={
  'revision':'R41','as_of_KST':'2026-11-01',
  'mathematical_status':'PASS: robust conditional bounds; retained scattered fields NOT computed',
  'pi_certificate':{'machin_terms':30,'rational_enclosure':[str(pi_l),str(pi_u)]},
  'material_envelope':{'frequency_Hz':f,'a_min_m':str(amin),'a_max_m':str(amax),
    'L_min_m':str(Lmin),'L_max_m':str(Lmax),'beta_min':str(betamin),'beta_max':str(betamax),
    'delta_min':str(deltamin),'delta_max':str(deltamax),
    'kperp_fraction_min':str(alpha_min),'kperp_fraction_max':str(alpha_max),
    'clearance_min_m':str(clearance_min),
    'input_E0_abs_max_Vperm':str(incident_E0_max),
    'continuum_VIE_residual_norm_target_Vperm':str(residual_norm_max)},
  'rational_proof':{'U14_sq_lt_T14max_sq':True,'T14max':str(T14_upper),
     'M14_all_envelope_near_lt_0.01':True,'M14_all_envelope_far_lt_0.001':True,
     'M13_single_mode_tail_lower_gt_3e-6':True,
     'M13_passivity_certificate_fails_full_residual_budget_at_admissible_corner':True,
     'proof_not_physical_error_lower_bound':True},
  'diagnostics':{'k0_m_inv':float(k_u),'xmax':float(xmax),'Cmax_m3':float(Cmax),
    'Knear_max':float(Knear_max),'Kfar_max_m':float(Kfar_max),
    'weighted_T14_upper':float(T14_upper),
    'weighted_T13_lower':float(T13_lower),
    'M14_29_modes_near_upper_Vperm':float(Knear_max*(T14_upper+residual_norm_max)),
    'M14_29_modes_far_upper_V':float(Kfar_max*(T14_upper+residual_norm_max)),
    'M13_27_modes_near_lower_on_CERTIFICATE_Vperm':float(Knear_max*(T13_lower+residual_norm_max)),
    'nominal_M13_near_R40_upper':float(old_nominal_near),
    'nominal_M13_margin_percent':float((target_near/old_nominal_near-1)*100),
    'mode_table':bounds},
  'temporal_ledger':{'R28_camera_exposure_ms':float(exposure*1000),
    'R28_g2_gate_count':gates,'gate_period_ns':float(interval*10**9),
    'g2_acquisition_ms':float(gated_acquisition*1000),'frame_ms':float(frame*1000),
    'G1_and_G2_integration_windows_identical':False,
    'temporal_identifiability_requires_stationarity_or_timestamped_distinct_estimands':True},
  'bandwidth_alternatives':{
    'R28_8_SPAD_MBps':float(r28_tag/10**6),
    '12_SPAD_if_R28_click_rate_MBps':float(r28_12_if_same_rate/10**6),
    'R29_12_SPAD_modified_fixture_MBps':float(r29_12_alternate/10**6),
    'different_fixtures_must_not_be_mixed':True},
  'not_provided': ['29 outgoing multiple-scattering vector solutions', 'actual continuous outgoing VIE residual for any retained solution', '780-nm finite cylinder vector Maxwell solution', 'actual hardware specifications/calibration/cooling/observations', 'verified beyond-standard-model coupling to new forces/extra dimensions']
}
(OUT/'R41_CERTIFICATE.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
with (OUT/'R41_PROOF_LOG.txt').open('w') as o:
    for k,v in result['diagnostics'].items():
        if k!='mode_table':o.write(f'{k}: {v}\n')
    o.write('PASS: pi rational interval; M14 robust upper; M13 worst-corner full allowance non-certification; timing fixtures distinct\n')
print(json.dumps(result['diagnostics'],indent=2))
