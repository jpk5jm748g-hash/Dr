#!/usr/bin/env python3
"""Q-LENS R55: certified nearest scalar optical-ledger balancing and local Maxwell trace obstruction.
The result concerns exactly the archived R52 full-cube voxel surrogate, not the true analytic cylinder.
All archived floats are interpreted as exact binary rational numbers. R54 angular power bound is reused unchanged.
"""
from pathlib import Path
from fractions import Fraction
import json, math
import numpy as np
from scipy.constants import epsilon_0
from mpmath import iv

ROOT=Path(__file__).resolve().parent
NPZ=(ROOT.parent/'R52_EXTENSION/R52_OPEN_COLLOCATION_Q20.npz')
if not NPZ.exists():
    NPZ=Path('/mnt/data/qlens_r54_work/QLENS_R53_20261101/R52_EXTENSION/R52_OPEN_COLLOCATION_Q20.npz')
PREVCERT=ROOT.parent/'R54_EXTENSION/R54_VALIDATED_INTERVAL_CERTIFICATE.json'
if not PREVCERT.exists():
    PREVCERT=Path('/mnt/data/qlens_r54_work/R54_VALIDATED_INTERVAL_CERTIFICATE.json')
Z=np.load(NPZ); P=Z['polarization']; CHI=Z['chi']; pts=Z['points']
assert P.shape==(1264,3)
assert np.allclose(pts[1109], [0.01625,-0.00125,-0.00125])
assert np.allclose(pts[1110], [0.01625,-0.00125,0.00125])
assert CHI[1109]==CHI[1110]
CERT=json.loads(PREVCERT.read_text())
iv.dps=55

def ival_float(x):
    n,d=float(x).as_integer_ratio()
    return iv.mpf(n)/d

def icplx(z):
    return iv.mpc(ival_float(z.real),ival_float(z.imag))

def parse_iv(arr):
    return iv.mpf([arr[0],arr[1]])

def eint(x):
    s=str(x)
    return s[1:-1].split(',') if ',' in s else [s,s]

def bounds(x):
    txt=str(x)
    assert txt.startswith('[') and txt.endswith(']') and ', ' in txt, txt
    return txt[1:-1].split(', ',1)

def sinci(t):
    # sinc(t)=sum_{n=0}^{11} (-1)^n t^{2n}/(2n+1)! + residual. |t|<0.8.
    out=iv.mpf(1); pw=iv.mpf(1);q=t*t
    for n in range(1,12):
        pw*=q;out+=(-1)**n*pw/math.factorial(2*n+1)
    return out+iv.mpf(['-1e-26','1e-26'])

pi=iv.pi; f=iv.mpf(30000000000); c=iv.mpf(299792458)
k=2*pi*f/c;K=pi*f*ival_float(epsilon_0);h=iv.mpf('0.0025')
tx=iv.mpf(3)/10;tz=iv.sqrt(iv.mpf(91)/100)
form=sinci(k*tx*h/2)*sinci(k*tz*h/2)
s=iv.mpc(0,0)
for p,pt in zip(P,pts):
    # All lattice positions are integer multiples of 1/800 m, checked from binary64 data.
    vi=np.rint(pt*800).astype(int)
    assert np.max(abs(pt-vi/800))<5e-17
    x=iv.mpf(int(vi[0]))/800
    z=iv.mpf(int(vi[2]))/800
    s += iv.exp(iv.mpc(0,-1)*k*(tx*x+tz*z))*icplx(p[1])
A=K*h**3*form*s
B=parse_iv(CERT['absorption_W_interval'])+parse_iv(CERT['radiated_power_W_interval_with_angular_error'])
assert B.a>0 and A.imag.a>0
# Im(alpha A)=B |alpha|^2. Locus circle center (b+i a)/(2B), radius |A|/(2B).
a=A.real;b=A.imag
cx=b/(2*B);cy=a/(2*B);rr=iv.sqrt(a*a+b*b)/(2*B)
dist=iv.sqrt((1-cx)**2+cy**2)
alphax=cx+rr*(1-cx)/dist
alphay=cy-rr*cy/dist
alpha=iv.mpc(alphax,alphay)
alphanorm=iv.sqrt(alphax**2+alphay**2)
shift=iv.sqrt((alphax-1)**2+alphay**2)
ident=b*alphax + a*alphay -B*(alphax**2+alphay**2)
# A zero exactly algebraically for every true (A,B) satisfying R54 enclosures;
# ordinary interval expression can have width due to dependency.
assert shift.b<iv.mpf('0.01')
# Strict original interface lower bound from the exact archived binary64 pair.
i,j=1109,1110
chi=icplx(CHI[i])
dx=icplx(P[i,0]-P[j,0]);dy=icplx(P[i,1]-P[j,1])
def abs2(z):return z.real*z.real+z.imag*z.imag
face0=iv.sqrt((abs2(dx)+abs2(dy))/abs2(chi))/2
face1=face0*alphanorm
assert face0.a>iv.mpf('0.7280')
assert face1.a>iv.mpf('0.70')
# Simple positive real amplitude balance (also exactly balances the scalar ledger).
real_gain=b/B
real_jump=face0*real_gain
# floating point diagnostic with same R54 central values (not a certificate)
E0=complex(float(A.real.mid),float(A.imag.mid)); BB=float(B.mid)
cc=complex(E0.imag,E0.real)/(2*BB)
R=abs(E0)/(2*BB)
alpha_calc=cc+R*(1-cc)/abs(1-cc)
gain=E0.imag/BB
out={
 'title':'Q-LENS R55: exact optical-power balancing cannot certify a Maxwell field',
 'scope':'R52 archived complete-cubic-voxel polarization and medium; not analytic curved cylinder or apparatus',
 'exact_equation':'Im(alpha*A) = B*|alpha|^2, A=K int Einc* dot P, B=Pabs+Psca',
 'exact_power_balance_locus':'circle centered at ((ImA)+ i(ReA))/(2B) with radius |A|/(2B)',
 'exact_nearest_alpha':'c+R*(1-c)/|1-c|, where c=i*conj(A)/(2B) and R=|A|/(2B)',
 'A_real_interval_W':bounds(a), 'A_imag_interval_W':bounds(b),
 'B_power_interval_W':bounds(B),
 'nearest_alpha_real_interval':bounds(alphax), 'nearest_alpha_imag_interval':bounds(alphay),
 'nearest_alpha_magnitude_interval':bounds(alphanorm),
 'nearest_alpha_distance_from_one_interval':bounds(shift),
 'positive_real_gain_interval':bounds(real_gain),
 'baseline_face_residual_Linf_lower_V_per_m':bounds(face0),
 'nearest_alpha_face_residual_Linf_lower_V_per_m':bounds(face1),
 'real_gain_face_residual_Linf_lower_V_per_m':bounds(real_jump),
 'diagnostic_nearest_alpha':[alpha_calc.real,alpha_calc.imag],
 'diagnostic_distance':abs(alpha_calc-1),
 'diagnostic_real_gain':gain,
 'exact_local_obstruction':'At internal face between archived voxels 1109,1110: Einc and Vout[P] have continuous tangential trace; P/chi has nonzero jump. Therefore sup|rho_E| >= |alpha|*|jump_t(P/chi)|/2, regardless of global optical-power balance.',
 'certified_thresholds':{'nearest_alpha_distance_lt':'0.01', 'residual_bound_gt_V_per_m':'0.70','original_target_V_per_m':'1e-5'},
 'status':'CLOSED for scalar optical-power repair and counterexample; NOT CLOSED for actual analytic-cylinder continuum Maxwell numerical accuracy.'
}
(ROOT/'R55_CERTIFICATE.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
print(json.dumps({key:out[key] for key in ['nearest_alpha_real_interval','nearest_alpha_imag_interval','nearest_alpha_distance_from_one_interval','baseline_face_residual_Linf_lower_V_per_m','nearest_alpha_face_residual_Linf_lower_V_per_m','positive_real_gain_interval','diagnostic_nearest_alpha','certified_thresholds']},indent=2))
