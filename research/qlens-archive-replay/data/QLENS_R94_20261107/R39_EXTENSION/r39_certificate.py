#!/usr/bin/env python3
"""Q-LENS R39: analytical certified angular-tail optimization and exact finite-cylinder
first Born Maxwell far field, checked by independent partial-wave quadrature.
Do not confuse Born approximation with the full finite-cylinder Maxwell solution.
"""
from pathlib import Path
import json,math,platform,csv,time
import numpy as np
import mpmath as mp
from scipy.special import jv
from numpy.polynomial.legendre import leggauss
ROOT=Path(__file__).resolve().parent
mp.mp.dps=85
P=mp.pi;c=mp.mpf('299792458');eps0=mp.mpf('8.8541878128e-12')
f=mp.mpf('30000000000'); k=2*P*f/c
radius=mp.mpf('.025'); length=mp.mpf('.01'); beta=mp.mpf('.5'); delta=mp.mpf('.03');kt=mp.mpf('.3')*k
C=P*radius**2*length*beta/(2*delta)
F=k*k*C/(4*P)
d=mp.mpf('.01')
NE=C/(4*P*d)*(k*k+2*k/d+2/d**2)
EPS_F=mp.mpf('1e-3') # V at Einc=1V/m
EPS_E=mp.mpf('1e-2') # V/m

def b(n,x):
 return (x/2)**n/mp.factorial(n)*mp.exp(x*x/(4*(n+1)))
def delta_M(M):
 x=kt*radius
 assert x/(2*(M+1))<1
 return 4*(b(M,x)/(1-x/(2*(M+1))) + b(M+2,x)/(1-x/(2*(M+3))))
rows=[]
for M in range(7,46):
 t=delta_M(M)
 residual_allow=min(EPS_F/F-t,EPS_E/NE-t)
 rows.append(dict(M=M,number_modes=2*M+1,incident_tail=mp.nstr(t,45),
  farfield_error_V_for_E0_1=mp.nstr(F*t,40),nearfield_error_V_per_m_for_E0_1=mp.nstr(NE*t,40),
  allowable_retained_residual_V_per_m=mp.nstr(residual_allow,40),
  tail_alone_both_goals=bool(F*t<=EPS_F and NE*t<=EPS_E),
  meets_goals_with_retained_residual_1e_5=bool(F*(t+mp.mpf('1e-5'))<=EPS_F and NE*(t+mp.mpf('1e-5'))<=EPS_E)))
assert next(r['M'] for r in rows if r['tail_alone_both_goals'])==14
assert next(r['M'] for r in rows if r['meets_goals_with_retained_residual_1e_5'])==15
# The analytical Born integral uses r^3 J_0(Qr):
#  int_0^a r^3 J0(qr) dr = a^3 J1(qa)/q-2a^2 J2(qa)/q^2.
# axial factor = L*sinc[(kz-k0*s_z)*L/2], sinc(x)=sin(x)/x.
kn=float(k); rr=float(radius); ll=float(length); bt=float(beta); dl=float(delta); kti=float(kt)
kzi=math.sqrt(kn*kn-kti*kti)
quad_nodes,quad_weights=leggauss(180)
Rrad=rr*(quad_nodes+1)/2
WRad=rr*quad_weights/2

def stable_radial_integral(q):
 if abs(q*rr) <1e-8:
  return rr**4/4  # forward direction
 z=q*rr
 return rr**3*jv(1,z)/q-2*rr**2*jv(2,z)/q**2

def prefactor(theta,phi):
 sv=np.array([math.sin(theta)*math.cos(phi), math.sin(theta)*math.sin(phi), math.cos(theta)])
 projection=np.eye(3)-np.outer(sv,sv)
 py=projection @ np.array([0,1,0],float)
 qx=kti-kn*sv[0]; qy=-kn*sv[1]
 qt=math.hypot(qx,qy)
 zz=(kzi-kn*sv[2])*ll/2
 sinc=1 if abs(zz)<1e-14 else math.sin(zz)/zz
 return py,qt,sinc

def born_exact(theta,phi):
 py,qt,sinc=prefactor(theta,phi)
 radial=stable_radial_integral(qt)
 integral= -2*math.pi*bt/(rr*rr*(1+1j*dl)) * radial *ll*sinc
 return kn**2/(4*math.pi)*integral*py

def born_modal(theta,phi,M=45):
 py,qt,sinc=prefactor(theta,phi)
 kv=kn*math.sin(theta)
 # Jacobi-Anger addition theorem (sum over m of J_m(kt r) J_m(kv r) exp(i m phi))
 # angle integrand correct independently of q_t: exact total from all m = J0(q_t r).
 a=0j
 for m in range(-M,M+1):
  a+=np.sum(WRad*Rrad**3*jv(m,kti*Rrad)*jv(m,kv*Rrad))*np.exp(1j*m*phi)
 amp=kn**2/2 * (-bt/(rr*rr*(1+1j*dl))) *ll*sinc*a
 return amp*py

scenarios=[(math.asin(.3),0.), (0.,0.),(math.radians(30),math.pi/4),
 (math.radians(50),math.pi/3),(math.radians(70),2*math.pi/3),
 (math.radians(85),math.pi), (math.radians(100),0.25),
 (math.radians(120),1.15)]
born_checks=[]
for theta,phi in scenarios:
 exact=born_exact(theta,phi)
 amp45=born_modal(theta,phi,M=45)
 amp14=born_modal(theta,phi,M=14)
 err45=float(np.linalg.norm(exact-amp45))
 err14=float(np.linalg.norm(exact-amp14))
 born_checks.append(dict(theta_deg=math.degrees(theta),phi_deg=math.degrees(phi),
    analytic_born_amplitude_magnitude_V=float(np.linalg.norm(exact)),
    m45_difference_V=err45,m14_difference_V=err14))
 assert err45<2e-12, (theta,phi,err45)
# radial direct independent quadrature for 3 examples
from scipy.integrate import quad
for theta,phi in scenarios[:3]:
 _,qt,_=prefactor(theta,phi)
 direct=quad(lambda r:r**3*jv(0,qt*r),0,rr,epsabs=1e-18)[0]
 closed=stable_radial_integral(qt)
 assert abs(direct-closed) <= 3e-14*rr**4, (qt,direct,closed)
forward=born_exact(math.asin(.3),0.)
forward_formula=-(kn**2*bt*rr**2*ll)/(8*(1+1j*dl))
assert abs(forward[1]-forward_formula)<2e-13
assert np.linalg.norm(forward[[0,2]])<1e-13
with open(ROOT/'R39_MODAL_CUTOFF.csv','w',newline='') as file:
 writer=csv.DictWriter(file,fieldnames=rows[0].keys());writer.writeheader();writer.writerows(rows)
cert={
 'metadata':{'date_KST':'2026-11-01','base_authority':'R38','hardware_tested':False,'material_measured':False},
 'material':{'frequency_hz':str(f),'cylinder_radius_m':str(radius),'cylinder_length_m':str(length),'beta':str(beta),'delta':str(delta),'k_transverse_over_k0':'0.30'},
 'coefficients':{'x_ka':mp.nstr(kt*radius,48),'C_m3':mp.nstr(C,48),
       'farfield_transfer_m':mp.nstr(F,48),'nearfield_transfer':mp.nstr(NE,48)},
 'modal_optimization':{
  'minimum_M_tail_only':14, 'number_modes_tail_only':29,
  'minimum_M_with_retained_residual_le_1e_5_Vperm':15,'number_modes_with_eta_1e_5':31,
  'M14':rows[14-7], 'M15':rows[15-7], 'M45':rows[45-7],
  'M14_full_error_targets_tail_only':True,
  'scope':'rigorous analytic Bessel majorant + R37/R38 passive Maxwell transfer; NOT a computed retained-field solution'},
 'born_reference':{
  'meaning':'exact analytic FIRST-ORDER Born reference for a finite radius, finite length cylinder in 3D; NOT the full multiple-scattering Maxwell solution',
  'first_Born_forward_y_amplitude_V_per_E0_1Vperm':{'re':forward_formula.real,'im':forward_formula.imag},
  'partial_wave_comparisons':born_checks,
  'max_absolute_difference_m45_V':max(c['m45_difference_V'] for c in born_checks),
  'max_absolute_difference_m14_V':max(c['m14_difference_V'] for c in born_checks),
  'independent_radial_quadrature_passed':True},
 'scope_restrictions':[
  'No exact retained Maxwell fields or continuum residual computed',
  'No actual 30fps hardware/optical/cryogenic/gravity/astronomy recordings',
  'No empirical claim about dark matter or new forces']
}
(ROOT/'R39_CERTIFICATE.json').write_text(json.dumps(cert,ensure_ascii=False,indent=2)+'\n')
print(json.dumps({'cutoff_M14':cert['modal_optimization']['M14'],
 'cutoff_M15':cert['modal_optimization']['M15'],
 'first_Born_forward_y':cert['born_reference']['first_Born_forward_y_amplitude_V_per_E0_1Vperm'],
 'max_Born_modal45_err_V':cert['born_reference']['max_absolute_difference_m45_V']},indent=2))
