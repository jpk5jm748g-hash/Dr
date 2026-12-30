#!/usr/bin/env python3
"""Directed-interval conclusion for the archived R52 *voxel surrogate*.
Requires R54_POWER_INTERVAL.json from certified root-bracket spherical cubature.
All P and chi values are represented exactly as their stored IEEE-754 binary64.
The fixed ε0 convention is the exact archived SciPy binary64 value; c is exact.
Z0 is set consistently to 1/(epsilon0*c) for the optical theorem.
"""
from pathlib import Path
import numpy as np, json, math
from fractions import Fraction as Fr
from scipy.constants import epsilon_0
from mpmath import iv
from r54_interval_power import mpc_exact_float,sinc_iv,as_str_interval
HERE=Path(__file__).resolve().parent
z=np.load((HERE.parent/'R52_EXTENSION/R52_OPEN_COLLOCATION_Q20.npz' if (HERE.parent/'R52_EXTENSION/R52_OPEN_COLLOCATION_Q20.npz').exists() else HERE/'QLENS_R53_20261101/R52_EXTENSION/R52_OPEN_COLLOCATION_Q20.npz'))
P=z['polarization'];chi=z['chi'];pts=z['points'];iv.dps=45
pi=iv.pi;h=iv.mpf('0.0025');c=iv.mpf(299792458)
f=iv.mpf(30000000000);k=2*pi*f/c
epsilon_0_ratio=epsilon_0.as_integer_ratio()
epsilon_0_i=iv.mpf(epsilon_0_ratio[0])/epsilon_0_ratio[1]
K=pi*f*epsilon_0_i
Zcons=1/(epsilon_0_i*c)
Zfixed=iv.mpf('376.7303134118051')
scaled=Zfixed/Zcons
part=[([mpc_exact_float(v) for v in row],mpc_exact_float(ch)) for row,ch in zip(P,chi)]
# Assert exact integer half-step center geometry and exact bound on voxel-corner radius
ixyz=np.rint(pts/.00125).astype(int)
assert np.max(np.abs(pts-ixyz*.00125))<3e-17
r2max=max(int(sum((abs(int(x))+1)**2 for x in row)) for row in ixyz)
# rmax^2 = r2max * (1/800)^2, since .00125 = 1/800
assert Fr(r2max,800*800) < Fr(2705,100000)**2
# Explicit scalar material terms
Pabs=iv.mpf(0);C=iv.mpf(0);M1=iv.mpf(0)
for vec, ch in part:
    amp=sum(q.real*q.real+q.imag*q.imag for q in vec)
    imch=ch.imag
    normchi=ch.real*ch.real+ch.imag*ch.imag
    Pabs+=imch*amp/normchi
    C+=normchi/imch
    M1+=iv.sqrt(amp)
Pabs=K*h**3*Pabs
C=C*h**3
M1=M1*h**3
# Exact cube integral of incident wave against constant P_y
inc_sx=iv.mpf(3)/10
inc_sz=iv.sqrt(iv.mpf(91)/100)
Fin=sinc_iv(k*inc_sx*h/2)*sinc_iv(k*inc_sz*h/2)
source_sum=iv.mpc(0,0)
for row,(vec,ch) in zip(ixyz,part):
 x=iv.mpf(int(row[0]))/800;zt=iv.mpf(int(row[2]))/800
 phase=iv.exp(iv.mpc(0,-1)*k*(inc_sx*x+inc_sz*zt))
 source_sum+=phase*vec[1]
Pext=K*h**3*Fin*source_sum.imag
# Rehydrate interval radiated power including wide post-serialization guard
D=json.loads((HERE/'R54_POWER_INTERVAL.json').read_text())
lo,hi=D['spherical_cubature_power_W_interval']
q=iv.mpf([lo,hi])+iv.mpf(['-1e-22','1e-22'])
pscat_q=q*scaled
# Exact-rational upper bound on angular cubature truncation;
# only easy integer/rational constants used, avoid optimistic kR.
N=55
KUP=Fr(629);RUP=Fr(2705,100000);MUP=Fr(51,10000000)
ZLOW=Fr(376);PI_LOW=Fr(314,100);PI_UP=Fr(3927,1250)
assert 2*PI_UP*Fr(30000000000,299792458)<KUP
r=(KUP*RUP)**(N+1)/math.factorial(N+1)
B=KUP*KUP*MUP/(4*PI_LOW)
qbound=(8*PI_UP/(2*ZLOW))*B*B*r*(2+r)
assert qbound < Fr(21,10000000000),float(qbound) # <2.1e-9 W
assert float(M1.b)<float(MUP)
pscat=pscat_q+iv.mpf(['-2.1e-9','2.1e-9'])
Delta=Pext-Pabs-pscat
assert float(Delta.b)<0
eta=(-Delta)/iv.sqrt(K*C*Pabs)
assert float(eta.a)>0.002,eta
# Strict pass target from outgoing exact integral enclosure
assert float(eta.a)>1e-5
out={
 'verified_target':'R52 archived voxel-medium candidate; NOT the exact analytic graded-cylinder scattering solution',
 'root_certification':'58 distinct disjoint degree-58 Legendre-root brackets, each with opposite polynomial signs; each corresponding weight enclosed by high-precision interval recurrence',
 'number_sphere_nodes':58*116,
 'finite_precision':'mpmath.iv 35-digit directed intervals for fixed binary64 P and chi; source grid is the intended exact rational h/2 lattice; fixed SI epsilon0 convention; post-serialization guard 1e-22 W',
 'exact_source_corner_radius_sq_rational':str(Fr(r2max,800*800)),
 'angular_error_bound_exact_rational':str(qbound),'angular_error_bound_W_float_upper':float(qbound),
 'incident_cell_factor_interval':as_str_interval(Fin),
 'C_weight_m3_interval':as_str_interval(C),
 'source_L1_upper_m2_interval':as_str_interval(M1),
 'extinction_W_interval':as_str_interval(Pext),
 'absorption_W_interval':as_str_interval(Pabs),
 'cubature_radiation_W_interval':as_str_interval(pscat_q),
 'radiated_power_W_interval_with_angular_error':as_str_interval(pscat),
 'power_imbalance_W_interval':as_str_interval(Delta),
 'eta_weighted_necessary_lower_V_per_m_interval':as_str_interval(eta),
 'strict_result':'eta_w > 0.002 V/m > 1e-5 V/m for this archived voxel extension. This is a rigorous rejection of this extension, not a proof of failure of every continuous Maxwell approximation.'
}
(HERE/'R54_VALIDATED_INTERVAL_CERTIFICATE.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
