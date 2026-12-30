#!/usr/bin/env python3
"""R45: exact Fourier-Bessel first-Born pattern of the same finite, radially graded cylinder as R44.
The formula is exact at FIRST Born order, not an exact full Maxwell solution.
Compare independent high precision mpmath numerical radial integration and SciPy Bessel closed expression.
"""
import json, math, cmath, pathlib
import mpmath as mp
import scipy.constants as const
import numpy as np
from scipy.special import jv
from scipy.integrate import quad
ROOT=pathlib.Path(__file__).resolve().parent
C=const.c
k=2*np.pi*30e9/C
A=.025;L=.010;BETA=.5;D=.03
inc_angle=math.asin(.3)

def rfac(z):
    if abs(z)<1e-4:
        # Compute convergent J0 series termwise; normalize by int r^3 at z=0
        return sum([((-1)**n)*z**(2*n)/(4**n*math.factorial(n)**2*(n+2)) *2 for n in range(7)])
    return 4*(jv(1,z)/z-2*jv(2,z)/(z*z))

def born_pattern(theta):
    qperp=k*(math.sin(inc_angle)-math.sin(theta))
    qz=k*(math.cos(inc_angle)-math.cos(theta))
    z=abs(qperp)*A
    t=qz*L/2
    longitudinal=np.sinc(t/np.pi)
    forward=-k*k*BETA*A*A*L/(8*(1+1j*D))
    return forward*rfac(z)*longitudinal

mp.mp.dps=75
mpk=2*mp.pi*mp.mpf('30000000000')/mp.mpf('299792458')
mpA=mp.mpf('0.025'); mpL=mp.mpf('0.010');mpb=mp.mpf('0.5');mpd=mp.mpf('0.03')
mpi=mp.asin(mp.mpf('0.3'))

def independent(theta):
    th=mp.mpf(str(theta))
    qp=mpk*(mp.sin(mpi)-mp.sin(th))
    qz=mpk*(mp.cos(mpi)-mp.cos(th))
    # 2 pi r^3 and an independent integral of J0 (no recurrence) + z integration
    radial=mp.quad(lambda rr: rr**3*mp.besselj(0,qp*rr),[0,mpA])
    if abs(qz)<mp.mpf('1e-50'): longitudinal=mpL
    else: longitudinal=2*mp.sin(qz*mpL/2)/qz
    integral=-mpb/(mpA**2*(1+1j*mpd)) *2*mp.pi*radial*longitudinal
    result=mpk**2/(4*mp.pi)*integral
    return complex(result)

points = [('forward',inc_angle),('normal',0.),('25 deg',math.radians(25)),('45 deg',math.radians(45)),('60 deg',math.radians(60)),('90 deg',math.pi/2),('backward',inc_angle+math.pi)]
rows=[]
for title,theta in points:
    f=born_pattern(theta)
    alt=independent(theta)
    diff=abs(f-alt)
    print(f'{title:10s} theta={theta:.10f} f={f.real:.12g}{f.imag:+.12g}j diff={diff:.3e}',flush=True)
    rows.append(dict(label=title,theta_rad=theta,born_exact_closed_form=[f.real,f.imag],mpmath_independent_integral=[alt.real,alt.imag],abs_difference_V=diff))
result={ 'status':'EXACT_FINITE_CYLINDER_FIRST_BORN_PATTERN_ONLY_NOT_FULL_SCATTERING',
         'parameters':dict(f_Hz=30e9,a_m=A,L_m=L,beta=BETA,delta=D,k_rad_m=k,incident_angle_rad=inc_angle),
         'formula':'E_infinity,y^(1)(s)=-(k^2 beta a^2 L)/(8(1+i delta)) [4 J1(z)/z-8 J2(z)/z^2] sinc(q_z L/2), z=a |k_inc,perp-k s_perp| for coplanar s, s_y=0, incident y polarization',
         'rows':rows,
         'max_double_vs_mp_abs_difference_V':max(row['abs_difference_V'] for row in rows),
         'continuum_29_mode_residual_calculated':False,
         'physical_multi_scattering_certified':False }
(ROOT/'R45_ANGULAR_BORN_CERTIFICATE.json').write_text(json.dumps(result,indent=2)+'\n')
