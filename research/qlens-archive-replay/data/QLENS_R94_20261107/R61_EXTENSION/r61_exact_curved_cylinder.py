#!/usr/bin/env python3
"""Q-LENS R61: exact rational verification of improved 30 GHz *true curved cylinder* theorem.

No use of historical voxel interval certificates is needed to certify the R61
Born-field residual lower bound. Exact arithmetic verifies the constants.
One-dimensional Bessel evaluations and quadratures are an optional numerical
DIAGNOSTIC for the analytic first-Born FAR field, not a validated
self-consistent continuous Maxwell solution or a residual upper bound.
"""
from __future__ import annotations
import json, math, csv, hashlib, os
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.special import jv
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent

def atan_partial(x,n):
    return sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n)),F(0))

# Machin: pi/4 = 4*atan(1/5)-atan(1/239). Sign of last terms verified
# from alternating-series theorem with strictly decreasing terms.
pi_lo=16*atan_partial(F(1,5),12)-4*atan_partial(F(1,239),5)
pi_hi=16*atan_partial(F(1,5),13)-4*atan_partial(F(1,239),4)
assert F('3.141592') < pi_lo < pi_hi < F('3.141593')
frequency=30_000_000_000
c=299_792_458
k_lo=F(628753,1000)
k_hi=F(628754,1000)
assert k_lo < 2*pi_lo*frequency/c < 2*pi_hi*frequency/c < k_hi

# Exact finite curved cylinder, its height L=2*l, beta and passive delta.
a=F(25,1000)
l=F(5,1000)
L=2*l
beta=F(1,2)
delta=F(3,100)
w_max=beta/delta
sqrt26_upper=F(509902,100000)       # sqrt(a*a+l*l) = l*sqrt(26)
assert sqrt26_upper**2>26
# asinh(x) = x - x^3/6 + 3x^5/40 - ..., alternating decreasing for x=1/5.
x=F(1,5)
asinh_hi=x-x**3/F(6)+F(3,40)*x**5
asinh_lo=asinh_hi-F(5,112)*x**7
assert asinh_lo>0
# Schur potential of a true disk cylinder maximized at its center:
# Imax = 2*pi * (l sqrt(a^2+l^2) +a^2 asinh(l/a) -l^2).
J_hi=l*l*sqrt26_upper+a*a*asinh_hi-l*l
J_lo=l*l*F(509901,100000)+a*a*asinh_lo-l*l
assert F(509901,100000)**2<26 and 0<J_lo<J_hi
# Kernel: ||K_rem|| <= (13/12) k^2/(4*pi*r) = 13*k^2/(48*pi*r)
# Case t<=7/2: |N_t|/t^2 <= 1/2 + t/6 <= 13/12.
# Case t>=7/2: |N_t|/t^2 <= 1+1/t^2 <= 1+4/49 <13/12.
assert F(1,2)+F(7,2)/6 == F(13,12)
assert 1+F(4,49)<F(13,12)
assert F(13,12)>1  # radial eigenvalue constant =1.
V_hi=1+F(13,24)*k_hi*k_hi*J_hi
V_lo=1+F(13,24)*k_lo*k_lo*J_lo
assert V_hi < F('49.54')
scalar_hi=F(667,20)                 # sqrt((1/delta)^2+1)
assert scalar_hi**2>(1/delta)**2+1
B_hi=scalar_hi+w_max*V_hi
M=860
assert B_hi<M

# Chebyshev exact continuous outgoing-operator POLYNOMIAL sufficiency.
# DOES NOT evaluate the polynomial as a numerical Maxwell field.
q_num=M-1;q_den=M+1
eta_index=5249
assert 2*pow(q_num,eta_index)*100_000 < pow(q_den,eta_index)
assert 2*pow(q_num,eta_index-1)*100_000 >= pow(q_den,eta_index-1)
far_coeff_hi=k_hi*k_hi*a*a*L*beta/(8*delta)
far_goal=F(485,10_000_000) # 4.85e-5 V
far_index=5275
assert 2*far_coeff_hi*pow(q_num,far_index)<far_goal*pow(q_den,far_index)
assert 2*far_coeff_hi*pow(q_num,far_index-1)>=far_goal*pow(q_den,far_index-1)

# Analytic continuous first Born source P_B = chi E_inc on the TRUE cylinder.
# For a forward cone with chord radius q_cap=1/40:
# |F_B(s)-F_B(d)| <= [2+k*sqrt(a^2+l^2)]q_cap*A < A/2,
# A = integral_D |chi| = beta*pi*a^2*L/(2*sqrt(1+delta^2)).
q_cap=F(1,40)
box_hi=F(26,1000)
assert box_hi**2>a*a+l*l
assert (2+k_hi*box_hi)*q_cap<F(1,2)
# The spherical cap area is EXACTLY pi*q_cap^2.
# Outgoing Maxwell optical identity:
# Im<P_B,V P_B> >= k^3/(16pi^2) * (pi*q_cap^2)*(A/2)^2.
# Cauchy bound: Im<P_B,V P_B> <= A*eta_w(P_B).
# => eta_B >= k^3*q_cap^2*beta*a^2*L/(128*sqrt(1+delta^2)).
sqrtloss_hi=F(1001,1000)
assert sqrtloss_hi**2>1+delta*delta
k_born_lower=F(628)
assert k_born_lower<k_lo
born_eta_lower=(k_born_lower**3*q_cap*q_cap*beta*a*a*L)/(128*sqrtloss_hi)
assert born_eta_lower>F('0.0037754')
assert born_eta_lower>F(377,100000) # 0.00377 >377 *1e-5
# An exact analytic value for the outgoing forward far-field of this *trial* source.
X_lo=k_lo*k_lo*beta*a*a*L/8
X_hi=k_hi*k_hi*beta*a*a*L/8
forward_real_lo=-X_hi/(1+delta*delta)
forward_real_hi=-X_lo/(1+delta*delta)
forward_imag_lo=X_lo*delta/(1+delta*delta)
forward_imag_hi=X_hi*delta/(1+delta*delta)
assert forward_real_lo<forward_real_hi<0<forward_imag_lo<forward_imag_hi

def H(u):
    """Exact radial Fourier form factor H=4(J1(u)/u-2 J2(u)/u^2)."""
    u=np.asarray(u,dtype=float)
    out=np.empty_like(u)
    tiny=np.abs(u)<1e-3
    t=u[tiny]
    out[tiny]=1-t*t/6+t**4/128-t**6/5760
    z=u[~tiny]
    out[~tiny]=4*(jv(1,z)/z-2*jv(2,z)/z**2)
    return out

k=float((2*pi_lo*frequency/c +2*pi_hi*frequency/c)/2)
a_fl=float(a);L_fl=float(L);de=float(delta);be=float(beta)
in_dir=np.array([0.3,0.0,math.sqrt(0.91)])
epol=np.array([0.,1.,0.])
assert abs(np.dot(in_dir,epol))<1e-14

# Analytic vector far field for trial P_B on curved cylinder:
# E_inf^B(s)= -k^2 beta a^2 L/(8(1+i delta)) H(k a |d_perp-s_perp|)
#           * sinc[k L (d_z-s_z)/2] (I-ss^T) E0.
def born_farfield(s):
    ss=np.asarray(s,float)
    assert ss.shape[-1]==3
    t=ss-in_dir
    u=k*a_fl*np.linalg.norm(t[...,:2],axis=-1)
    v=k*L_fl*(in_dir[2]-ss[...,2])/2
    spatial=H(u)*np.sinc(v/np.pi)
    polarization=epol-ss*np.sum(ss*epol,axis=-1)[...,None]
    coeff=-(k*k*be*a_fl*a_fl*L_fl)/(8*(1+1j*de))
    return coeff*spatial[...,None]*polarization

# Special-function formula checked against direct radial quadrature at
# 0.0,0.5,2.0,5.0,12.0 (diagnostic only, no numerical interval statement).
quadrature_checks=[]
for u in [0.0,0.5,2.,5.,12.]:
    numerical=4*quad(lambda t:t**3*jv(0,u*t),0,1,epsabs=1e-13,epsrel=1e-13)[0]
    formula=float(H(np.array([u]))[0])
    assert abs(numerical-formula)<3e-12,(u,numerical,formula)
    quadrature_checks.append({'u':u,'H_bessel':formula,'H_1d_quadrature':numerical})

# Actually evaluate the source's *analytic* outgoing farfield on 361 angles.
# This is the 1st Born trial source only, NOT the actual Maxwell solution.
thetas=np.linspace(0,np.pi,361)
dirs=np.stack([np.sin(thetas),np.zeros_like(thetas),np.cos(thetas)],axis=1)
far=born_farfield(dirs)
forward=born_farfield(in_dir.reshape(1,3))[0]
assert float(forward_real_lo)<forward[1].real<float(forward_real_hi)
assert float(forward_imag_lo)<forward[1].imag<float(forward_imag_hi)
assert np.max(np.abs(far[:,[0,2]]))<1e-14
angle_path=HERE/'R61_FIRST_BORN_CURVED_CYLINDER_ANGULAR.csv'
with angle_path.open('w',newline='') as f:
    wr=csv.writer(f)
    wr.writerow(['theta_deg','Ey_real_V','Ey_imag_V','abs_Ey_V', 'status'])
    for deg,yy in zip(np.degrees(thetas),far[:,1]):
        wr.writerow([f'{deg:.8f}',f'{yy.real:.14e}',f'{yy.imag:.14e}',f'{abs(yy):.14e}','EXACT_GEOMETRY_TRIAL_SOURCE_NOT_SELF_CONSISTENT'])
fig,ax=plt.subplots(figsize=(9.1,4.8))
ax.plot(np.degrees(thetas),np.abs(far[:,1]),linewidth=2,label=r'$|E_{\infty,y}^{\rm Born}|$')
ax.axvline(math.degrees(math.asin(0.3)),color='grey',linestyle='--',alpha=.6,label='Incident direction')
ax.set_xlim(0,180)
ax.set_xlabel('Outgoing polar angle in x-z plane (degrees)')
ax.set_ylabel('Far-field electric amplitude (V)')
ax.set_title('30 GHz true curved cylinder: analytically evaluated first-Born far field')
ax.grid(alpha=.25)
ax.legend(frameon=False,fontsize=9)
ax.text(.99,.94,'NOT A SELF-CONSISTENT\nMAXWELL SOLUTION',transform=ax.transAxes,
        horizontalalignment='right',verticalalignment='top',fontsize=9,color='darkred')
fig.tight_layout()
fig.savefig(HERE/'R61_FIRST_BORN_CURVED_CYLINDER_FARFIELD.png',dpi=175)
plt.close(fig)

result={
 'project':'Q-LENS R61: exact cylinder Schur + global dyadic kernel + certified Born failure',
 'date_KST':'2026-11-02',
 'basis':'standard outgoing free-space Maxwell dyadic, optical identity, exact analytic cylinder',
 'physically_retained':{'frequency_Hz':frequency,'radius_m':'0.025','height_m':'0.010','beta':'0.5','delta':'0.03',
                        'Einc':'1 V/m transverse plane wave, d=(0.3,0,sqrt(0.91)), E0=(0,1,0)'},
 'kernel':{'global_pointwise_bound':'||K_rem(x)|| <= 13*k^2/(48*pi*|x|)',
           'tangential_polarization_split':'t=k*r<=7/2 vs t>=7/2',
           'physical_cylinder_schur_integral':'sup_x integral_D |x-y|^-1 dy = 2*pi*J, J=l*sqrt(a^2+l^2)+a^2*asinh(l/a)-l^2',
           'J_rational_upper':str(J_hi),'J_rational_lower':str(J_lo),
           'V_operator_strict_upper':str(float(V_hi)),'B_operator_strict_upper':str(float(B_hi)),
           'certified_V_lt':'49.54','certified_B_lt':'860'},
 'exact_chebyshev_operator':{'spectrum_H_in':'[1,860^2]','eta_degree':eta_index,
    'far_degree':far_index,'eta_target_V_per_m':'1e-5','far_target_V':'4.85e-5',
    'eta_upper_display':2*(float(F(q_num,q_den))**eta_index),
    'far_upper_display':2*float(far_coeff_hi)*float(F(q_num,q_den))**far_index,
    'continuum_operator_numerically_evaluated':False},
 'true_cylinder_first_born':{
    'source':'P_B(x)=chi(x) E0 exp(i k d*x) on D',
    'Maxwell_constitutive_residual':'rho_B=V_out P_B (not zero)',
    'far_field_angular_formula':'-k^2 beta a^2 L/[8(1+i delta)] * H(k*a*|d_perp-s_perp|)*sinc(k*L*(d_z-s_z)/2)*(I-ss^T)*E0',
    'H':'4[J1(u)/u-2*J2(u)/u^2], H(0)=1',
    'forward_far_y_V':{'real':forward[1].real,'imag':forward[1].imag},
    'forward_real_rational_interval':[str(forward_real_lo),str(forward_real_hi)],
    'forward_imag_rational_interval':[str(forward_imag_lo),str(forward_imag_hi)],
    'angular_samples_n':len(thetas),'quadrature_crosscheck':quadrature_checks,
    'cone_chord_radius':'1/40','amplitude_relative_in_cone':'>1/2',
    'weight_residual_strict_lower_rational':str(born_eta_lower),
    'weight_residual_strict_lower_display_V_per_m':float(born_eta_lower),
    'proved_conservative_lower_V_per_m':'0.0037754',
    'acceptance_target_V_per_m':'1e-5',
    'conclusion':'REJECTED first Born field for true curved cylinder; no conclusion about exact self-consistent solution'},
 'proof_and_numerics_split':{
    'exact_arithmetic':['Machin pi brackets','kernel split constants','cylinder integral bounds','B norm','both polynomial indices','Born cap & eta lower','forward far-field intervals'],
    'floating_diagnostics':['1D Bessel quadrature crosscheck','361-point analytic far-field sampling'],
    'unperformed':['numerical self-consistent curved-cylinder Maxwell solve',
                    'rigorous continuum upper residual for an executed physical solution',
                    '780 nm full-wave hardware integration or observations']},
 'dependencies':{'R60 proof source sha256':hashlib.sha256((ROOT/'R60_EXTENSION'/'R60_SHARP_MAXWELL_CERTIFICATE_EN.tex').read_bytes()).hexdigest(),
                 'R57 proof source sha256':hashlib.sha256((ROOT/'R57_EXTENSION'/'R57_PASSIVE_WEIGHTED_MAXWELL_CERTIFICATE_EN.tex').read_bytes()).hexdigest()}
}
(HERE/'R61_CERTIFICATE.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({'V_upper':float(V_hi),'B_upper':float(B_hi),
    'chebyshev_eta_degree':eta_index,'chebyshev_far_degree':far_index,
    'born_weighted_residual_lower':float(born_eta_lower),
    'born_forward_farfield':[forward[1].real,forward[1].imag],
    'angular_samples':len(thetas),'quadrature_checks':quadrature_checks},indent=2))
