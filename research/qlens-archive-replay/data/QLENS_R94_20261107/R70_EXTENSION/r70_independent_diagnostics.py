#!/usr/bin/env python3
"""Non-proof numerical cross-check of R70 dyadic certificate formulas."""
import os,sys,json
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import erfc,iv
from math import pi,sqrt
from fractions import Fraction
HERE=Path(__file__).resolve().parent
# Run from the working checkout or from the cumulative ZIP's R70_EXTENSION.
legacy=HERE/'inputs'/'R67_EXTENSION'
if not legacy.exists():
    legacy=HERE.parent/'R67_EXTENSION'
assert (legacy/'r67_vector_26_modes.py').is_file(),legacy
sys.path.insert(0,str(legacy))
from r67_vector_26_modes import Problem,chi,dchi,A
j=json.loads((HERE/'R70_STATIC_GAUSSIAN_TAIL_CERTIFICATE.json').read_text())
d=np.load(HERE/'R70_FROZEN_R67_ALL_MODES.npz')
n=np.load(HERE/'R70_FROZEN_R69_CARDINAL_SPLINES.npz')
p=Problem(10,8)
assert np.array_equal(p.rcard.c,n['r_card_coeff'])
assert np.array_equal(p.zcard.c,n['z_card_coeff'])
rng=np.random.default_rng(20261105)
r=rng.uniform(0,A,600)
z=rng.uniform(-.005,.005,600)
B=p.basis(r,z);Br=p.basis(r,z,dr=1); Bz=p.basis(r,z,dz=1)
worstP=0.;worstQ=0.;q_m0=0.
for m in range(14):
 er=B@d['E_r'][m];ep=B@d['E_phi'][m];ez=B@d['E_z'][m]
 drer=Br@d['E_r'][m]; dzez=Bz@d['E_z'][m]
 pol=chi(r)*np.sqrt(abs(er)**2+abs(ep)**2+abs(ez)**2)
 q=(dchi(r)+chi(r)/r)*er+chi(r)*drer+1j*m*chi(r)/r*ep+chi(r)*dzez
 Pmax=float(np.max(abs(pol)));Qmax=float(np.max(abs(q)))
 row=j['rows'][m]
 Pu=float(Fraction(row['P']));Qu=float(Fraction(row['Q']))
 assert Pmax<Pu and Qmax<Qu,(m,Pmax,Pu,Qmax,Qu)
 worstP=max(worstP,Pmax/Pu);worstQ=max(worstQ,Qmax/Qu)
 if m==0:q_m0=Qmax
T=13.
f0=quad(lambda rr:rr*erfc(T*rr),0,2,epsabs=1e-15)[0]
f1=quad(lambda rr:erfc(T*rr)+(2*T*rr/sqrt(pi))*np.exp(-(T*rr)**2),0,2,epsabs=1e-14)[0]
assert abs(f0-1/(4*T*T))<2e-12
assert abs(f1-2/(sqrt(pi)*T))<2e-11
r0=0.009; rp=0.007; zz=0.001; t=35
phi=(np.arange(8192)+.5)*2*pi/8192
n1=np.mean(np.cos(phi)*np.exp(-t*t*(r0*r0+rp*rp+zz*zz-2*r0*rp*np.cos(phi))))*2*pi
n2=2*pi*np.exp(-t*t*(r0*r0+rp*rp+zz*zz))*iv(1,2*t*t*r0*rp)
assert abs(n1-n2)<5e-14
output={'scope':'diagnostic only - no continuum quadrature proof','max_modal_P_ratio':worstP,'max_modal_divP_ratio':worstQ,'m0_sample_divP_max':q_m0,'gaussian_tail_L1_numeric':f0,'gaussian_tail_L1_exact_float':1/(4*T*T),'gaussian_derivative_tail_L1_numeric':f1,'gaussian_derivative_tail_L1_exact_float':2/(sqrt(pi)*T),'bessel_angle_test_error':abs(n1-n2),'cardinal_coefficients_match_original_SciPy':True,'all_checks':'PASS'}
(HERE/'R70_INDEPENDENT_DIAGNOSTIC.json').write_text(json.dumps(output,indent=2)+'\n')
print(json.dumps(output,indent=2))
