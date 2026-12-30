#!/usr/bin/env python3
"""Q-LENS R37: self-contained high-precision checks of a passive-scattering truncation theorem.

Physical case: R36 vacuum exterior, Drude finite cylinder at 30 GHz. This verifies
closed-form constants and sharp inequalities, not the uncomputed retained harmonics,
full electromagnetic radiating solution, optical 780 nm lens, or hardware performance.
"""
import json, math, hashlib
from pathlib import Path
import mpmath as mp
import numpy as np
ROOT=Path(__file__).resolve().parent
mp.mp.dps=85
c=mp.mpf('299792458')
eps0=mp.mpf('8.8541878128e-12')
mu0=mp.mpf('1.25663706212e-6')
a=mp.mpf('0.025'); L=mp.mpf('0.010')
beta=mp.mpf('0.5'); coll=mp.mpf('0.03')
freq=mp.mpf('30000000000')
w=2*mp.pi*freq
k=w/c
x=k*a
x_design=mp.mpf('0.30')*x  # exact transverse wave number in R36 verifier
M=45

def Bessel_majorant(n, argument=x):
    return (argument/2)**n / mp.factorial(n) * mp.exp(argument*argument/(4*(n+1)))

def delta(M, argument=x):
    return 4*(Bessel_majorant(M,argument)/(1-argument/(2*(M+1))) +
              Bessel_majorant(M+2,argument)/(1-argument/(2*(M+3))))

assert delta(45)>0
R36_sources=[ROOT/'QLENS_R36_20261101/R36_EXTENSION/R36_NUMERICAL_CERTIFICATE.json',
             ROOT.parent/'R36_EXTENSION/R36_NUMERICAL_CERTIFICATE.json']
R36_path=next((p for p in R36_sources if p.is_file()),None)
if R36_path is None:
    raise FileNotFoundError('Unpacked R36_EXTENSION/R36_NUMERICAL_CERTIFICATE.json required for replay')
R36_original=json.loads(R36_path.read_text())
delta_R36=mp.mpf(R36_original['angular']['M_bounds']['45']['vector_uniform_bound'])
assert abs(delta(M)-delta_R36) / delta(M)<mp.mpf('1e-15')

# Analytically chi=-q/(1+i*coll), eps_im=q*coll/(1+coll**2),
# with q=beta*(r/a)**2; at r=0 use the continuous limit q/coll.
C=mp.pi*a*a*L*beta/(2*coll)
C_quadrature=mp.quad(lambda r: 2*mp.pi*L*(beta/coll)*(r/a)**2*r, [0,a])
assert abs(C-C_quadrature)<mp.mpf('1e-70')
assert delta(45, x_design)<delta(45,x)

G=k*k*C/(4*mp.pi)
far=G*delta(M)
far_design=G*delta(M,x_design)
Pscatter=(w*eps0/8)*C*delta(M)**2
Pscatter_design=(w*eps0/8)*C*delta(M,x_design)**2
Pabs=(w*eps0/2)*C*delta(M)**2

# Compare with the original majorant direct coefficient sum, both formulae.
vec_direct=4*mp.fsum(Bessel_majorant(n-1)+Bessel_majorant(n+1) for n in range(M+1,M+250))
assert delta(M)>vec_direct
assert abs(delta(M)-delta_R36)/delta(M)<mp.mpf('1e-15')

def near_bounds(distance):
    d=mp.mpf(str(distance))
    Elec=C*delta(M)/(4*mp.pi*d)*(k*k+2*k/d+2/(d*d))
    Mag=w*eps0*C*delta(M)/(4*mp.pi*d)*(k+1/d)
    return (Elec,Mag)

# Independent dyadic tensor eigenvalue numerics: the bound used in R37
# must dominate both transverse and radial eigenvalues for any separation>=d.
for D in ['0.005','0.01','0.025','0.1','1','20']:
    R=mp.mpf(D)
    tang=abs(k*k+1j*k/R-1/(R*R))/(4*mp.pi*R)
    radial=abs(-2j*k/R+2/(R*R))/(4*mp.pi*R)
    envelope=(k*k+2*k/R+2/(R*R))/(4*mp.pi*R)
    assert envelope>=max(tang,radial)

# Bessel-based source-free incident cylindrical Fourier projection:
# each large-m Fourier component is smaller than the certified majorant.
for r in [mp.mpf('0'),mp.mpf('0.005'),a]:
    for nn in [40,44,46,48,50,60]:
        assert abs(mp.besselj(nn,k*r))<=Bessel_majorant(nn)
        assert abs(mp.besselj(nn,mp.mpf('0.30')*k*r))<=Bessel_majorant(nn,x_design)

def fmt(v,n=25): return mp.nstr(v,n)
out={
  'metadata': {'date_KST':'2026-11-01', 'version':'R37',
      'scope':'30GHz passive finite cylinder, exact outgoing free-space Maxwell scattering only',
      'not_verified':'retained |m|<=45 full-vector scattering computation, experimental hardware, 780nm optical lens'},
  'input': {'R36_file':'R36_NUMERICAL_CERTIFICATE.json','R36_angular_M45':str(delta_R36),
      'radius_m':str(a),'length_m':str(L),'frequency_Hz':str(freq),
      'beta':str(beta),'collision_ratio_nu_over_omega':str(coll),'M':M,'R36_kperp_over_k0':'0.30',
      'vacuum_c_m_per_s':str(c),'epsilon0_F_per_m':str(eps0)},
  'analytic': {
      'chi':'-beta*(r/a)^2/(1+i*delta)',
      'epsilon_im':'beta*delta*(r/a)^2/(1+delta^2)',
      'chi2_over_epsilon_im':'beta*(r/a)^2/delta',
      'integral_C_expression':'pi*a^2*L*beta/(2*delta)',
      'passivity_inequality':'A<=B, P_sca<=(omega*epsilon0/8)*B',
      'farfield':'|E_infty,tail|<=(k0^2/(4*pi))*C*delta_M*|E0|',
      'nearfield_E':'C*delta_M*(k0^2+2*k0/d+2/d^2)/(4*pi*d)*|E0|',
      'nearfield_H':'omega*epsilon0*C*delta_M*(k0+1/d)/(4*pi*d)*|E0|'},
  'computed': {
      'k0_per_m':fmt(k), 'k0a':fmt(x),'delta_M':fmt(delta(M)),
      'delta_direct_series_majorant':fmt(vec_direct),
      'C_m3':fmt(C),'C_independent_quadrature_m3':fmt(C_quadrature),
      'kperp_a_design':fmt(x_design), 'delta_M_design':fmt(delta(M,x_design)),
      'farfield_coefficient_m_times_E0':fmt(far),
      'farfield_coefficient_design_m_times_E0':fmt(far_design),
      'scattered_tail_power_W_for_E0_1Vpm':fmt(Pscatter),
      'scattered_tail_power_design_W_for_E0_1Vpm':fmt(Pscatter_design),
      'absorbed_tail_power_conservative_W_for_E0_1Vpm':fmt(Pabs),
      'nearfield_d_0p01m': {'E_bound_Vpm_per_1Vpm':fmt(near_bounds('.01')[0]),
                            'H_bound_Apm_per_1Vpm':fmt(near_bounds('.01')[1])},
      'nearfield_d_0p1m': {'E_bound_Vpm_per_1Vpm':fmt(near_bounds('.1')[0]),
                           'H_bound_Apm_per_1Vpm':fmt(near_bounds('.1')[1])},
      'nearfield_d_1m': {'E_bound_Vpm_per_1Vpm':fmt(near_bounds('1')[0]),
                         'H_bound_Apm_per_1Vpm':fmt(near_bounds('1')[1])},
      'angular_table': [{ 'M':i, 'incident_bound':fmt(delta(i)),
                         'design_incident_bound':fmt(delta(i,x_design)),
                         'scattered_farfield_coefficient_m':fmt(G*delta(i)),
                         'design_farfield_coefficient_m':fmt(G*delta(i,x_design)),
                         'scattered_power_W_E0_1Vpm':fmt((w*eps0/8)*C*delta(i)**2)}
                         for i in [30,35,40,45,50,55]]
  },
  'passed_checks': ['R36_M45_consistency','C_closed_form_vs_independent_quadrature',
      'analytic_bessel_series_majorant','dyadic_eigenvalues_within_nearfield_bound',
      'R36_Bessel_coefficients_sampling','sharper_design_kperp_cutoff'],
  'limitations':['Applies only to passive delta=0.03 and specified transverse plane wave (tight) or generic-angle plane wave (conservative)' ,'Farfield bound for omitted scattering harmonics; retained solver error unverified',
      'Nearfield bound for scattered wave only; known incident field to be added without truncation',
      'Does not establish physical measurement, manufacturing stability or nonstandard energy']
 }
p=ROOT/'R37_PASSIVE_SCATTERING_CERTIFICATE.json'
p.write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
print('PASS R37 PASSIVITY CERTIFICATE')
for key,val in out['computed'].items():
 if key!='angular_table': print(key, val)
print('certificate_sha256',hashlib.sha256(p.read_bytes()).hexdigest())
