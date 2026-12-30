#!/usr/bin/env python3
"""R77 exact-rational outgoing sine-kernel of *all* source volume for
frozen R74 TE0 at one original interior observation point.
No cosine-kernel, static electric term, other modes, or full residual certified.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import factorial, comb
import json,hashlib,sys,time
import numpy as np
P=Path(__file__).resolve().parent
import r76_certified_log_moment as old
import r76_exact_polynomial_log_panel as source_poly
r0=old.r0;z0=old.z0;a=old.a;L=old.L;f=old.f;c=old.c
JMAX=70
MAX_P=2*JMAX+2
MAX_Q=2*JMAX
coeff=np.load(old.SOURCE)['E_phi'];assert coeff.shape==(14,10)
start=time.monotonic()
# Entire source cylinder: s in [0,a], t in [-L/2,L/2].
# E_phi(s,t)=(s/a) sum_{i,j}c_ij T_i(2(s/a)^2-1)T_j(2t/L),
# P(s,t)=(-1/2)/(1+.03i)*(s/a)^3*sum...
TR=source_poly.Ts_poly([Q(-1),Q(0),Q(2)],14)
TZ=source_poly.Ts_poly([Q(0),Q(1)],10)
# Radial integrals (without prefactor a^(p+1)):
R=[[sum((v/Q(p+4+t) for t,v in enumerate(TR[i])),Q(0)) for i in range(14)] for p in range(MAX_P+1)]
# Axial moments (without prefactor L/2): 
# Z[q,j]=int_-1^1 T_j(y)*(L*y/2-z0)^q dy exactly.
Tmon=[[Q(2,t+1+u) if (t+u)%2==0 else Q(0) for u in range(10)] for t in range(MAX_Q+1)]
Z={}
for q in range(0,MAX_Q+1,2):
    w=[comb(q,t)*(L/2)**t*(-z0)**(q-t) for t in range(q+1)]
    Z[q]=[sum((cst*sum((vv*Tmon[t][u] for u,vv in enumerate(TZ[j])),Q(0)) for t,cst in enumerate(w)),Q(0)) for j in range(10)]
chi_re=Q(-1,2)/(1+Q(3,100)**2); chi_im=-chi_re*Q(3,100)
coeff_r=[[Q(float(coeff[i,j].real)) for j in range(10)] for i in range(14)]
coeff_i=[[Q(float(coeff[i,j].imag)) for j in range(10)] for i in range(14)]
W={}
for q,ax in Z.items():
    W[q]=(
       [sum((coeff_r[i][j]*ax[j] for j in range(10)),Q(0)) for i in range(14)],
       [sum((coeff_i[i][j]*ax[j] for j in range(10)),Q(0)) for i in range(14)])

M={}
def moment(p,q):
    if q%2:raise ValueError('q must be even')
    key=(p,q)
    if key not in M:
       row=R[p];wr,wi=W[q]
       er=sum((row[i]*wr[i] for i in range(14)),Q(0))
       ei=sum((row[i]*wi[i] for i in range(14)),Q(0))
       factor=a**(p+1)*L/2
       M[key]=(factor*(chi_re*er-chi_im*ei),factor*(chi_re*ei+chi_im*er))
    return M[key]

def powermoment(m,d):
    re=Q(0);im=Q(0);fm=factorial(m)
    for v in range(m+1):
       for s in range(m-v+1):
         rem=m-v-s
         co=Q(fm,factorial(v)*factorial(s)*factorial(rem))*r0**(2*rem)
         rr,ii=moment(d+2*s,2*v)
         re+=co*rr;im+=co*ii
    return re,im

Cr=[];Ci=[]
for j in range(1,JMAX+1):
    re=Q(0);im=Q(0)
    for p in range((j-1)//2+1):
        m=j-2*p-1
        rr,ii=powermoment(m,2*p+2)
        co=-Q(factorial(j),factorial(p)*factorial(p+1)*factorial(m))*r0**(2*p+1)
        re+=co*rr;im+=co*ii
    scalar=Q((-1)**j,2)*(Q(2)*f/c)**(2*j+3)/factorial(2*j+1)
    Cr.append(scalar*re);Ci.append(scalar*im)
    if j in (1,20,40,60,70):print('TERM',j,'time',round(time.monotonic()-start,2),flush=True)

# Outward rational pi interval; retain 60-decimal directed rounding.
SCALE=10**60
lo=Q(old.pi[0].numerator*SCALE//old.pi[0].denominator,SCALE)
hi=Q(-((-old.pi[1].numerator*SCALE)//old.pi[1].denominator),SCALE)
assert lo<=old.pi[0]<=old.pi[1]<=hi

def interval_sum(A):
    v=(Q(0),Q(0))
    for j,cj in enumerate(A,1):
        lo_j=lo**(2*j+3); hi_j=hi**(2*j+3)
        ss=(cj*lo_j,cj*hi_j) if cj>=0 else (cj*hi_j,cj*lo_j)
        v=(v[0]+ss[0],v[1]+ss[1])
    return v
Sr=interval_sum(Cr);Si=interval_sum(Ci)

# Global bound |P| <= (1/2) sum(|Re c|+|Im c|) with s/a<=1.
S=sum((abs(Q(float(v.real)))+abs(Q(float(v.imag))) for v in coeff.ravel()),Q(0))
# Across entire cylinder, r0+s+|t-z0| <= 1179/28000 < 1/23 m, k<630.
assert r0+a+L/2+abs(z0)==Q(1179,28000)<Q(1,23)
U=(Q(630**2,3) *a*(a*L)*(S/2) *Q(630)**(2*JMAX+3)*Q(1,23)**(2*JMAX+2)/factorial(2*JMAX+3))
assert U<Q(2,10**39),float(U)
# i*(Sr+iSi)=-Si+iSr
Dre=(-Si[1]-U,-Si[0]+U)
Dim=(Sr[0]-U,Sr[1]+U)

def fmt_pair(v,nd=38):
    aa,bb=v;scale=10**nd
    l=aa.numerator*scale//aa.denominator
    h=-((-bb.numerator*scale)//bb.denominator)
    def fm(n):
        s='-' if n<0 else '';n=abs(n)
        return s+str(n//scale)+'.'+str(n%scale).zfill(nd)
    return [fm(l),fm(h)]

out={
    'scope':'all source points in physical 3D curved cylinder for the original saved 14x10 complex m=0 TE0 trial at one interior target, r0=13/1120,z0=-1/2000 m',
    'operator_term':'outgoing sine kernel contribution only i*k^2/(4pi) int_D s P int_0^(2pi) cos(theta) sin(kR)/R dtheta ds dt',
    'coefficients_sha256':hashlib.sha256(old.SOURCE.read_bytes()).hexdigest(),
    'jmax':JMAX,'whole_cylinder_r_m':'[0,1/40]','whole_cylinder_z_m':'[-1/200,1/200]',
    'analytical_identity':'(1/(2pi)) integral cos(theta) R^(2j) dtheta = -j! sum_{p>=0,2p+1<=j} (r0*s)^(2p+1)*(r0^2+s^2+(t-z0)^2)^(j-2p-1)/(p!(p+1)!(j-2p-1)!)',
    'exact_global_moments':'Separable polynomial T_i(2u^2-1) and T_j(y) integrated rationally over u in [0,1] and y in [-1,1]; coefficients c_ij treated as exact IEEE binary64 dyadics.',
    'tail_bound_exact_rational_lt':'2e-39 V/m',
    'tail_bound_fraction':str(U),
    'pi_enclosure_1e_minus_60':[str(lo),str(hi)],
    'certified_interval_V_m':{'Re':fmt_pair(Dre),'Im':fmt_pair(Dim)},
    'interval_width_V_m':{'Re':float(Dre[1]-Dre[0]),'Im':float(Dim[1]-Dim[0])},
    'midpoint_diagnostic_V_m':{'Re':float((Dre[0]+Dre[1])/2),'Im':float((Dim[0]+Dim[1])/2)},
    'caveat':'No cosine dynamic kernel, no static kernel, no remaining 26 modes, and no complete Maxwell residual certification.',
    'runtime_seconds':round(time.monotonic()-start,2)
}
assert Dre[0]<Dre[1] and Dim[0]<Dim[1]
(P/'R77_GLOBAL_SINE_TE0_CERTIFICATE.json').write_text(json.dumps(out,indent=2)+'\n')
print('GLOBAL SINE',out['certified_interval_V_m'],flush=True)
print('WIDTHS',out['interval_width_V_m'],'TAIL',float(U),'TIME',out['runtime_seconds'],flush=True)
