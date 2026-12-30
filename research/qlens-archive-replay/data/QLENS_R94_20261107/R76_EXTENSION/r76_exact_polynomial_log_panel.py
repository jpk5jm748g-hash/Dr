#!/usr/bin/env python3
"""Exact log-singular integral of *entire* original R74 TE0 polynomial on
one R75 shared-node panel. Exact Fraction polynomial arithmetic and rigorous
rational special-function interval enclosures; not the complete Maxwell field.
"""
import json, hashlib
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
import r76_certified_log_moment as old

P=Path(__file__).resolve().parent
source=old.SOURCE
coeff=np.load(source)['E_phi']; assert coeff.shape==(14,10)

def trim(a):
 while len(a)>1 and a[-1]==0:a.pop()
 return a
def padadd(a,b):
 o=[Q(0)]*max(len(a),len(b))
 for i,v in enumerate(a):o[i]+=v
 for i,v in enumerate(b):o[i]+=v
 return trim(o)
def pol_mul(a,b):
 o=[Q(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):o[i+j]+=x*y
 return trim(o)
def scaled(a,k):return trim([k*v for v in a])
def Ts_poly(x,n):
 v=[[Q(1)],x]
 while len(v)<n:v.append(padadd(scaled(pol_mul(x,v[-1]),2),scaled(v[-2],-1)))
 return v[:n]

# Local x=(r-r0)/h, y=(z-z0)/b in [-1,1]^2.
# chi E_phi= -(1/2)/(1+0.03 i) * ((13+x)/28)^3 *
# sum c_pq T_p(2*((13+x)/28)^2-1) T_q((y-1)/10).
rad=padadd(scaled(pol_mul([Q(13),Q(1)],[Q(13),Q(1)]),Q(1,392)),[Q(-1)])
ax=[Q(-1,10),Q(1,10)]
TR=Ts_poly(rad,14);TZ=Ts_poly(ax,10)
rpref=scaled(pol_mul(pol_mul([Q(13),Q(1)],[Q(13),Q(1)]),[Q(13),Q(1)]),Q(1,28**3))
radpoly=[pol_mul(t,rpref) for t in TR]

# Store 30 x 10 bivariate exact complex coefficients as rational fractions.
nr=30;nz=10
Er=[[Q(0) for _ in range(nz)]for _ in range(nr)]
Ei=[[Q(0) for _ in range(nz)]for _ in range(nr)]
for j in range(14):
 for k in range(10):
  w=complex(coeff[j,k]); cr=Q(float(w.real));ci=Q(float(w.imag))
  for p,r_coeff in enumerate(radpoly[j]):
   for q,z_coeff in enumerate(TZ[k]):
    Er[p][q]+=cr*r_coeff*z_coeff
    Ei[p][q]+=ci*r_coeff*z_coeff
# chi prefactor
chi_r=Q(-1,2)/(1+Q(3,100)**2);chi_i= -chi_r*Q(3,100)
Pr=[[chi_r*Er[i][j]-chi_i*Ei[i][j] for j in range(nz)] for i in range(nr)]
Pi=[[chi_r*Ei[i][j]+chi_i*Er[i][j] for j in range(nz)] for i in range(nr)]
assert sum(v!=0 for row in Pr for v in row)>100
# Re-evaluate P at panel center: x=0,y=0; should equal old.P_r, old.P_i.
assert Pr[0][0]==old.P_r and Pi[0][0]==old.P_i

# Symbolic basis c0 + cL*L0 + cA*atan(14/25) + cP*pi
# L0=log(ell / hypot(h,b))
def lin(c=Q(0),l=Q(0),t=Q(0),pi=Q(0)):return (c,l,t,pi)
def la(a,b):return tuple(x+y for x,y in zip(a,b))
def ls(a,x):return tuple(y*x for y in a)

def j_even(n,s,theta_atan):
 """J_n(s)=int_0^1 v^n/(s^2+v^2)dv.
 theta_atan means atan(1/s)= alpha*theta+ beta*pi.
 """
 assert n%2==0
 j=ls(theta_atan,1/s)
 for i in range(2,n+1,2):j=la(lin(c=Q(1,i-1)),ls(j,-s*s))
 return j

def B_even(n,s,theta_atan):
 # int[-1,1] v^n log(ell/sqrt((s*b)^2 + (b*v)^2))dv
 # where L0 = log(ell/sqrt(h^2+b^2)) shared.
 assert n%2==0
 return ls(la(lin(l=1),j_even(n+2,s,theta_atan)), Q(2,n+1))

h=old.hr;b=old.hz
s_h=h/b;s_b=b/h
th_h=lin(t=1) # atan(b/h) = theta
th_b=lin(t=-1,pi=Q(1,2)) # atan(h/b) = pi/2-theta
Bm_h=[B_even(q,s_h,th_h) for q in range(0,nz,2)]
Bm_b=[B_even(p,s_b,th_b) for p in range(0,nr,2)]

def M(p,q):
 """Scaled log moment (no h*b): int[-1,1]^2 x^p y^q log(ell/rho)."""
 if p%2 or q%2:return lin()
 surface=la(ls(Bm_h[q//2],2),ls(Bm_b[p//2],2))
 return ls(la(surface,lin(c=Q(4, (p+1)*(q+1)))), Q(1,p+q+2))

# Exact complex coefficient contraction with all logarithmic moments.
mr=lin();mi=lin()
for p in range(nr):
 for q in range(nz):
  if p%2 or q%2:continue
  mom=M(p,q)
  mr=la(mr,ls(mom,Pr[p][q]))
  mi=la(mi,ls(mom,Pi[p][q]))
# Actual log panel = k^2/(4pi)*2*h*b*moment = 2*pi*(f/c)^2*h*b*moment.
L0=old.scale(old.logx,Q(1,2))
def eval_lin(a):
 o=old.exact(a[0]);o=old.add(o,old.scale(L0,a[1]));o=old.add(o,old.scale(old.angle,a[2]));o=old.add(o,old.scale(old.pi,a[3]));return o
R=eval_lin(mr);I=eval_lin(mi)
factor=old.scale(old.pi,2*(old.f/old.c)**2*h*b)
V_r=old.mul(factor,R);V_i=old.mul(factor,I)
print('Full P(x,y) logarithmic singular panel:')
print('V_r',old.fmt(V_r))
print('V_i',old.fmt(V_i))
print('V_r vs constant-only',float(V_r[0]-old.S_r[0]),'V_i vs constant-only',float(V_i[0]-old.S_i[0]))
print('numerical width',float(V_r[1]-V_r[0]),float(V_i[1]-V_i[0]))

# Independently evaluate 2D moment by Duffy quadrature for logarithm (diagnostic only)
from scipy.special import roots_legendre
from scipy.special import eval_chebyt
from numpy.polynomial.chebyshev import chebval2d
numcoeff=coeff
r0=float(old.r0);z0=float(old.z0);hh=float(h);bb=float(b);ee=float(old.ell)

def field(u,v):
 r=r0+hh*u;z=z0+bb*v
 xr=2*(r/float(old.a))**2-1;xz=2*z/float(old.L)
 E=(r/float(old.a))*chebval2d(xr,xz,numcoeff)
 chi= -.5*(r/float(old.a))**2/(1+.03j)
 return chi*E

def numerical_moment(order=60):
 xx,ww=roots_legendre(order);xx=(xx+1)/2;ww=ww/2
 val=0j
 for signx in (-1,1):
  for signy in (-1,1):
   for typ in (0,1):
    u0=xx[:,None];v0=xx[None,:];w2=ww[:,None]*ww[None,:]
    if typ==0:uu=signx*u0+np.zeros_like(v0);vv=signy*u0*v0
    else:uu=signx*u0*v0;vv=signy*u0+np.zeros_like(v0)
    rho=np.sqrt((hh*uu)**2+(bb*vv)**2)
    jac=u0
    val+=np.sum(w2*jac*field(uu,vv)*np.log(ee/rho))
 return val*hh*bb*2*np.pi*(float(old.f)/float(old.c))**2

qchecks={}
for n in (16,32,64,96):
 a=numerical_moment(n)
 qchecks[str(n)]={'Re':float(a.real),'Im':float(a.imag),'difference_abs_to_interval_center':abs(a-complex(float((V_r[0]+V_r[1])/2),float((V_i[0]+V_i[1])/2)))}
 print('Duffy',n, a, 'diff',qchecks[str(n)]['difference_abs_to_interval_center'])
assert qchecks['96']['difference_abs_to_interval_center'] < 1e-10

out={
 'claim':'full polynomial-weighted logarithmic portion of one R75 TE0 singular panel, exactly certified; not entire static panel, not dynamic full Maxwell residual',
 'field_npz_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
 'panel':'(i,j)=(6,4) zero-based, r0/a=13/28, z0=-1/2000 m, radius halfwidth 1/1120 m, axial halfwidth 1/2000 m',
 'polynomial_degrees':{'r_local':29,'z_local':9},
 'log_reference_ell_m':'1/40',
 'rigorous_interval_complex_V_m':{'Re':old.fmt(V_r),'Im':old.fmt(V_i)},
 'constant_P0_singular_part_complex_V_m':{'Re':old.fmt(old.S_r),'Im':old.fmt(old.S_i)},
 'independent_singular_duffy_numerics':qchecks,
 'method':'exact dyadic Chebyshev -> rational power coefficients; divergence theorem for logarithmic moments; 1D rational recurrence j_n; rational enclosed atan, logarithm and pi',
 'remainder_caveat':'No certified integral of H or outgoing dynamic remainder; no 27-mode global residual upper bound.'}
(P/'R76_EXACT_FULL_POLYNOMIAL_LOG_PANEL.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
