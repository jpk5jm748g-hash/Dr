#!/usr/bin/env python3
"""R77 exact-rational certificate for the outgoing sine part on the R76
frozen, single self source panel. The real cosine kernel, the static remainder,
other panels, other modes, and Maxwell residual are *not* certified by this code.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import factorial, comb
import json,hashlib,sys,time
import numpy as np

HERE=Path(__file__).resolve().parent
import r76_exact_polynomial_log_panel as poly
import r76_certified_log_moment as old

r0=old.r0; h=old.hr; b=old.hz; f=old.f; c=old.c
Pr=poly.Pr; Pi=poly.Pi
NI=len(Pr); NJ=len(Pr[0]); assert (NI,NJ)==(30,10)
JMAX=45
MAX_P=2*JMAX+2
MAX_Q=2*JMAX

# Radial power moments R[p,i] = int_-1^1 (r0 + h*x)^p x^i dx.
# Recurrence computes these exactly with rational arithmetic.
R0=[Q(2,i+1) if i%2==0 else Q(0) for i in range(NI+MAX_P+1)]
rad=[]
v=R0
for p in range(MAX_P+1):
    rad.append(v[:NI])
    v=[r0*v[i]+h*v[i+1] for i in range(len(v)-1)]

# Axial moments: source z = z0+b*y, v=z-z0=b*y.
# A[q][i] = int_-1^1 dy sum_j P[i,j]* (b*y)^q.
axr={};axi={}
for q in range(0,MAX_Q+1,2):
    weighted=[Q(2)*b**q/Q(j+q+1) if j%2==0 else Q(0) for j in range(NJ)]
    axr[q]=[sum((Pr[i][j]*weighted[j] for j in range(NJ)),Q(0)) for i in range(NI)]
    axi[q]=[sum((Pi[i][j]*weighted[j] for j in range(NJ)),Q(0)) for i in range(NI)]

mom={}
def moment(p,q):
    """int_Q P(s,v)*s**p*v**q ds dv (complex exact rational pair)."""
    if q%2:return Q(0),Q(0)
    key=(p,q)
    if key not in mom:
       a=rad[p];ar=axr[q];ai=axi[q]
       mom[key]=(h*b*sum((ar[i]*a[i] for i in range(NI)),Q(0)),
                 h*b*sum((ai[i]*a[i] for i in range(NI)),Q(0)))
    return mom[key]

# (1/(2pi)) int_0^(2pi) cos(theta) R**(2j) dtheta
#   = -j! * sum_{p>=0, 2p+1<=j}
#       (r0*s)^(2p+1)*(r0^2+s^2+v^2)^(j-2p-1)
#         /(p!*(p+1)!*(j-2p-1)!).
# Source moment of s*P times this polynomial is exactly rational.

def poly_power_moment(power, s_degree):
    """Integral P(s,v)*s**s_degree * (r0**2+s**2+v**2)**power over self Q."""
    re=Q(0); im=Q(0); fac=factorial(power)
    for vs in range(power+1):
       vpart=2*vs
       vmult=fac//factorial(vs)
       for sr in range(power-vs+1):
           remain=power-vs-sr
           coef=Q(fac, factorial(vs)*factorial(sr)*factorial(remain))*r0**(2*remain)
           a,b_=moment(s_degree+2*sr,vpart)
           re+=coef*a;im+=coef*b_
    return re,im

start=time.monotonic()
# Finite series D_sin = i/2 sum_{j=1}^J (-1)^j k^(2j+3)/(2j+1)!
#                        * int_Q s*P*H_j ds dv.
# k=(2 f/c) pi, H_j is above, so D_sin = i sum (a_j pi^(2j+3)), a_j dyadic/rational.
cr=[];ci=[]
for j in range(1,JMAX+1):
    rr=Q(0);ii=Q(0)
    for p in range((j-1)//2+1):
        power=j-2*p-1
        s_degree=2*p+2
        a,b_=poly_power_moment(power,s_degree)
        scalar= -Q(factorial(j), factorial(p)*factorial(p+1)*factorial(power))*r0**(2*p+1)
        rr+=scalar*a;ii+=scalar*b_
    factor=Q((-1)**j,2)*Q(2*f/c)**(2*j+3)/factorial(2*j+1)
    cr.append(factor*rr);ci.append(factor*ii)
    if j in (1,10,20,30,40,45): print('MOMENT',j, 'elapsed',round(time.monotonic()-start,2),flush=True)

# Rigorous rational pi bounds rounded OUTWARDS to 10^-60.
SCALE=10**60
pi_lo=Q(old.pi[0].numerator*SCALE//old.pi[0].denominator,SCALE)
pi_hi=Q(-((-old.pi[1].numerator*SCALE)//old.pi[1].denominator),SCALE)
assert pi_lo<=old.pi[0]<=old.pi[1]<=pi_hi

def eval_polynomial(C,lo,hi):
    out=(Q(0),Q(0))
    for idx,x in enumerate(C):
        expo=2*(idx+1)+3
        lowp=lo**expo; highp=hi**expo
        term=(x*lowp,x*highp) if x>=0 else (x*highp,x*lowp)
        out=(out[0]+term[0],out[1]+term[1])
    return out

# Coefficients of complex series S; actual D_sin = i*S = -Im S + i Re S.
real_s=eval_polynomial(cr,pi_lo,pi_hi)
imag_s=eval_polynomial(ci,pi_lo,pi_hi)

# Tail for sin(kR)/R after j=JMAX by Taylor-Lagrange remainder, valid for ALL real R.
# bound k<630, R<1/40, |P|<=sum(|Re c|+|Im c|)/16, s<1/80,
# |Q|=1/560000, phi int abs cos phi =4, pi>3.
coeff=np.load(old.SOURCE)['E_phi']
S=sum((abs(Q(float(v.real)))+abs(Q(float(v.imag))) for v in coeff.ravel()),Q(0))
assert S<Q(10)
U=(Q(630**2,3) *Q(1,80)*Q(1,560000)*(S/16)
   *Q(630)**(2*JMAX+3)*Q(1,40)**(2*JMAX+2)/factorial(2*JMAX+3))
assert U<Q(2,10**34),U

# Range for D_sin after the rigorous infinite-series truncation:
# S = ReS + i ImS, iS = -ImS + i ReS
interval_re=(-imag_s[1]-U,-imag_s[0]+U)
interval_im=(real_s[0]-U,real_s[1]+U)

# For display only: truncate at 28 fractional digits with exact outward rounding.
def fmt_pair(v,ndigits=30):
    a,b_=v;scale=10**ndigits
    lower=a.numerator*scale//a.denominator
    upper=-((-b_.numerator*scale)//b_.denominator)
    def form(x):
        pre='-' if x<0 else ''
        xx=abs(x)
        return pre+str(xx//scale)+'.'+str(xx%scale).zfill(ndigits)
    return [form(lower),form(upper)]

certificate={
    'scope':'actual R74 frozen TE0 polynomial on one specific R75 self panel, r0=13/1120, z0=-1/2000, hr=1/1120, hz=1/2000 m',
    'operator_term':'Outgoing dynamic sine (imaginary-kernel) part only: i*k^2/(4pi) int_Q s P(s,t) int_0^(2pi) cos(phi)*sin(kR)/R dphi ds dt',
    'coefficient_npz_sha256':hashlib.sha256(old.SOURCE.read_bytes()).hexdigest(),
    'jmax':JMAX,
    'analytical_identity':'(1/(2pi)) integral cos(phi) R^(2j) dphi = -j! sum_{p>=0,2p+1<=j} (r0*s)^(2p+1)*(r0^2+s^2+v^2)^(j-2p-1)/(p!(p+1)!(j-2p-1)!)',
    'panel_moment_method':'exact Fraction polynomial coefficients (degree r=29 z=9), moment recurrences R[p+1,i]=r0*R[p,i]+h*R[p,i+1], explicit axial even moments, finite binomial convolution; no spatial/angle quadrature',
    'tail_bound_exact_rational_lt':'2e-34 V/m',
    'tail_bound_exact_rational':str(U),
    'pi_lower_upper_outward_1e_minus_60':[str(pi_lo),str(pi_hi)],
    'certified_interval_V_m':{'Re':fmt_pair(interval_re),'Im':fmt_pair(interval_im)},
    'rigorous_interval_widths_V_m':{'Re':format(float(interval_re[1]-interval_re[0]),'.8e'),'Im':format(float(interval_im[1]-interval_im[0]),'.8e')},
    'central_diagnostic_V_m':{'Re':float((interval_re[0]+interval_re[1])/2),'Im':float((interval_im[0]+interval_im[1])/2)},
    'other_terms_status':'NO certification of dynamic cosine kernel ((cos(kR)-1)/R), static H regular term, remaining source cells, other 26 modes, or global Maxwell residual',
    'seconds_elapsed':round(time.monotonic()-start,2),
}
assert interval_re[0]<interval_re[1] and interval_im[0]<interval_im[1]
(HERE/'R77_CERTIFIED_OUTGOING_SINE_PANEL.json').write_text(json.dumps(certificate,indent=2)+'\n')
print('CERTIFIED SINE:',certificate['certified_interval_V_m'],flush=True)
print('WID',certificate['rigorous_interval_widths_V_m'],'SECONDS',certificate['seconds_elapsed'],flush=True)
