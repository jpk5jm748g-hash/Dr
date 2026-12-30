#!/usr/bin/env python3
"""Rigorous, exact-rational, all-source-cylinder Taylor truncation bound for
real-valued cosine outgoing correction of frozen R74 TE0 mode at original
r0,z0.  This certifies the *tail* only, NOT the finite sum's integrals.
"""
import json,math,hashlib
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
P=Path(__file__).resolve().parent;F=P/'source/R74_TE0_14x10_SOLUTION.npz'
C=np.load(F)['E_phi']; assert C.shape==(14,10)
assert hashlib.sha256(F.read_bytes()).hexdigest()=='b9546c225c20108adcdee2ab0ff6243c9fd080630f106735324cdbf6362e7c13'
S=sum((abs(Q(float(z.real)))+abs(Q(float(z.imag))) for z in C.ravel()),Q(0))
assert S<Q(10)
J=70;a=Q(1,40);L=Q(1,100);r0=Q(13,1120);z0=Q(-1,2000)
assert r0+a+(L/2+abs(z0))==Q(1179,28000)<Q(1,23)
# For all source points: |P(s,z)|< S/2*(s/a)^3; source Jacobian = s.
# |Taylor cosine remainder over (cos(kR)-1)/R|
# <= k^(2J+2) R^(2J+1)/(2J+2)!, including R=0.
# int_0^(2pi) |cos(theta)|dtheta=4; pi>3; k<630.
# int_0^a ds int_-L/2^L/2 dt s*(s/a)^3 = L*a^2/5.
U=(Q(630**2,3)*(S/2)*L*a*a/Q(5)
   *Q(630)**(2*J+2)*Q(1,23)**(2*J+1)/math.factorial(2*J+2))
assert U<Q(92,10**42) # 9.2e-41
# Independent rigorous loose upper bound with S<10, no float needed.
Uloose=(Q(630**2,3)*Q(5)*L*a*a/Q(5)
   *Q(630)**(2*J+2)*Q(1,23)**(2*J+1)/math.factorial(2*J+2))
assert U<=Uloose and Uloose<Q(1,10**40)
print('COSINE TAYLOR GLOBAL U <9.2e-41 V/m; actual exact-rational bound',float(U))
out={
 'claim':'Uniform global source-cylinder Taylor truncation for the outgoing cosine correction at the original single m=0 observation point; finite partial sum itself is NOT certified',
 'npz_sha256':hashlib.sha256(F.read_bytes()).hexdigest(),
 'geometry':'r0=13/1120, z0=-1/2000, source radius a=1/40 m and height L=1/100 m',
 'original_complex_binary64_coefficient_L1':str(S),
 'J':J,'kernel':'g(R)=(cos(kR)-1)/R; continuous extension g(0)=0; |g(R)|<=k^2 R/2 and |g\'(R)|<=k^2/2',
 'rigorous_lagrange_pointwise_bound':'k^(2J+2)*R^(2J+1)/(2J+2)!',
 'rational_global_tail_bound':str(U),
 'bound_strictly_lt_V_m':'9.2e-41',
 'scope':'one frozen TE0 field and one observation point, integration over all source points and angles; does not bound finite cosine sum, static other source panels or all 27 modal residuals',
 'proof_facts':['k<630 via pi<22/7, c=299792458 and f=30e9','pi>3','R<1/23','|P|<=S/2*(s/a)^3','int|cos(phi)|dphi=4']}
(P/'R78_CERTIFIED_COSINE_GLOBAL_TAIL.json').write_text(json.dumps(out,indent=2)+'\n')
