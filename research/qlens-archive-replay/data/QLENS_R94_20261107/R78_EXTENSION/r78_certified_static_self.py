#!/usr/bin/env python3
"""Certified regular static TE0 self-panel integral via complementary elliptic K
expansion and exact dyadic polynomial/log moments.  No full-cylinder claim.
"""
import json,hashlib,time,math
from functools import lru_cache
from collections import defaultdict
from pathlib import Path
from fractions import Fraction as Q
import numpy as np

T0=time.monotonic();HERE=Path(__file__).resolve().parent
import sys
sys.path.insert(0,str(HERE/'source'))
import r76_certified_log_moment as old
import r76_exact_polynomial_log_panel as pol

Pr=pol.Pr; Pi=pol.Pi; Np=len(Pr);Nq0=len(Pr[0])
h=old.hr;b=old.hz; r0=old.r0;ell=old.ell; d0=2*r0
JMAX=5; UMAX=26
Rmax2=h*h+b*b;Dmin=d0-h;Dmax=d0+h+b # coarse upper, safe
u_bound=2*h/d0+Rmax2/d0**2
Xmax=Rmax2/d0**2; q_bound=Rmax2/Dmin**2
assert u_bound<Q(1,10) and q_bound<Q(1,400) and Xmax<Q(1,400)

# symbolic constant basis (constant, log(ell/sqrt(h^2+b^2)), atan(b/h), pi, log(4d0/ell)).
def v(*xs):
 return tuple(Q(x) for x in xs)
Z=v(0,0,0,0,0)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(a,c):return tuple(x*c for x in a)

# Log monomial formula: full [-1,1]^2. Valid p,q even, otherwise odd symmetry.
def Jeven(n,s,th):
 assert n%2==0
 acc=scale(th,1/s)
 for i in range(2,n+1,2):acc=add(v(Q(1,i-1),0,0,0,0),scale(acc,-s*s))
 return acc
@lru_cache(None)
def log_monomial(p,q):
 if p%2 or q%2:return Z
 B_h=scale(add(v(0,1,0,0,0),Jeven(q+2,h/b,v(0,0,1,0,0))),Q(2,q+1))
 B_b=scale(add(v(0,1,0,0,0),Jeven(p+2,b/h,v(0,0,-1,Q(1,2),0))),Q(2,p+1))
 return scale(add(add(scale(B_h,2),scale(B_b,2)),v(Q(4,(p+1)*(q+1)),0,0,0,0)),Q(1,p+q+2))
@lru_cache(None)
def moments(i,j):
 # Return (plain real, plain imag, log basis real, log basis imag)
 ir=Q(0);ii=Q(0);lr=Z;li=Z
 for p in range(Np):
  if (p+i)%2:continue
  for q in range(Nq0):
   if (q+j)%2:continue
   x=Q(4,(p+i+1)*(q+j+1))
   pr=Pr[p][q];pi=Pi[p][q]
   ir+=pr*x;ii+=pi*x
   lm=log_monomial(p+i,q+j)
   lr=add(lr,scale(lm,pr));li=add(li,scale(lm,pi))
 return ir,ii,lr,li

# polynomial for X=rho^2/d0^2 and u=(D^2-d0^2)/d0^2
X={(2,0):h*h/d0**2,(0,2):b*b/d0**2}
u={(1,0):2*h/d0,(2,0):h*h/d0**2,(0,2):b*b/d0**2}
def mulpoly(A,B):
 out=defaultdict(Q)
 for (i,j),a in A.items():
  for (p,q),b0 in B.items():out[(i+p,j+q)]+=a*b0
 return {k:v for k,v in out.items() if v}
Xpow=[{(0,0):Q(1)}];upow=[{(0,0):Q(1)}]
for n in range(JMAX+2):Xpow.append(mulpoly(Xpow[-1],X))
for j in range(UMAX):upow.append(mulpoly(upow[-1],u))
@lru_cache(None)
def integrated_poly(n,j):
 pol=mulpoly(Xpow[n],upow[j]); ir=Q(0);ii=Q(0);lr=Z;li=Z
 for (a,b),co in pol.items():
  ppr,ppi,pjr,pji=moments(a,b)
  ir+=co*ppr;ii+=co*ppi
  lr=add(lr,scale(pjr,co));li=add(li,scale(pji,co))
 return ir,ii,lr,li

def a_coeff(n):
 return Q(math.comb(2*n,n)**2,16**n)
def harmonic(n):return sum((Q(1,i) for i in range(1,n+1)),Q(0))
def bn(n):return 2*(harmonic(2*n)-harmonic(n))
def bindiff(alpha,j):
 co=Q(1); diff=Q(0)
 for i in range(j):
  co*=Q(alpha-i,i+1)
  diff+=Q(1,alpha-i)
 return co,co*diff

# 5-basis: constant, L0, theta, pi, Lambda.
Sr=Z;Si=Z
for n in range(JMAX+1):
 an=a_coeff(n); A=4*n+1; C=A*bn(n)+2
 for part in (0,1):
  power=n+part;alpha=Q(1,2)-power
  coef=2*an*(1 if part==0 else -1)
  for j in range(UMAX+1):
   beta, dbeta=bindiff(alpha,j)
   pr,pi,lr,li=integrated_poly(power,j)
   # each value: beta*A*log(ell/rho) + beta*A*Lambda + (-beta*C+ A/2*dbeta)
   cr=add(add(scale(lr,coef*beta*A),v(coef*pr*(-beta*C+Q(A,2)*dbeta),0,0,0,0)),v(0,0,0,0,coef*pr*beta*A))
   ci=add(add(scale(li,coef*beta*A),v(coef*pi*(-beta*C+Q(A,2)*dbeta),0,0,0,0)),v(0,0,0,0,coef*pi*beta*A))
   Sr=add(Sr,cr);Si=add(Si,ci)
 print('K',n,'elapsed',time.monotonic()-T0,flush=True)
# subtract 2 log(ell/rho)
_,_,Lr,Li=moments(0,0)
Sr=add(Sr,scale(Lr,-2));Si=add(Si,scale(Li,-2))

# interval for Lambda = log(26/7) = log 2 + log(13/7)
Lambda=old.add(old.log2,old.atanh_log_for_x(Q(13,7),100))
# old.logx: log(ell^2/(h^2+b^2)), so 0.5*logx = L0
L0=old.scale(old.logx,Q(1,2))
consts=[old.exact(Q(1)),L0,old.angle,old.pi,Lambda]
def eval_lin(x):
 a=old.exact(Q(0))
 for c,t in zip(x,consts):a=old.add(a,old.scale(t,c))
 return a
# Factor k^2/(4pi)*hr*hz = pi (f/c)^2 hr hz
factor=old.scale(old.pi,(old.f/old.c)**2*h*b)
Vr=old.mul(factor,eval_lin(Sr));Vi=old.mul(factor,eval_lin(Si))

# Rigorous K(q) expansion tail bound, using simple rational upper bound L<=? under q^n.
# Dmin = d0-h, Dmax = d0+h+b, rho_max=sqrt(h^2+b^2).
# Need L=log(4D/rho)>0; for rho^2*log(4 Dmax/rho), this is monotone in rho on [0,rho_max].
# We bound log(4Dmax/rho_max)<6, which is checked by conservative rational bound rho_max > h and 4Dmax/h < exp(6).
assert 4*Dmax/h < 200 and sum((Q(6**j,math.factorial(j)) for j in range(7)),Q(0))>200
# rho^2 log bound via rho^2 log(4Dmax/rho) monotonic for rho<=rho_max, and L(rho_max) <6.
# q^n L <= q_bound^n * 6 for all n>=1; b_n<=2. Hence |L-b_n|<= L+2.
N=JMAX+1;q0=q_bound
sumgeom=q0**N/(1-q0)
sumn=q0**N*Q(N-(N-1)*q0,(1-q0)**2)
# n>N, |(4n+1)(L-b_n)-2| <= (4n+1)(L+2)+2 <= 32n+10 with 6 bound.
Ktail=(Dmax/r0)*(32*sumn+10*sumgeom)
# Cauchy remainder |w^alpha| and |w^alpha log w| on |u|<=u_bound, rho-circle radius 1/2
# |log(1+u)|<=ln2<1, |(1+u)^alpha|<=2^(ceil(abs(alpha))+1)
# coeff remainder <= M*(2u_bound)^(Umax+1)/(1-2u_bound).
assert 2*u_bound<Q(1,5)
Pmax=Q(10,16) # since S<10 and s/a<=1/2
panel_area=4*h*b
# ∫log(ell/rho) over panel exactly old.J; upper upper positive.
Jgeom=old.J[1]
assert old.J[0]>0
Utail=Q(0)
for n in range(JMAX+1):
 A=4*n+1;C=A*bn(n)+2
 for part in (0,1):
  power=n+part;alpha=Q(1,2)-power
  M=2**(int(abs(alpha))+2)
  rem=Q(M)*(2*u_bound)**(UMAX+1)/(1-2*u_bound)
  # max contribution per n/branch after integration; (L0+Lambda) has finite positive integral,
  # bound Lambda<2 and |C|<=(4n+1)*2+2.
  Lvol=Jgeom+2*panel_area
  Utail+=2*a_coeff(n)*Xmax**power*rem*Pmax*(A*Lvol + C*panel_area + Q(A,2)*panel_area)
# convert absolute bound from source moment integral to E field: k^2/(4pi)*h*b <= 630^2/12 *h*b
# Ktail uniform pointwise H bound, integral panel area; Utail is integrated source.
Eerr=Q(630**2,12)*h*b*(Ktail*Pmax*panel_area+Utail)
assert Eerr<Q(61,10**23),(float(Eerr),float(Ktail),float(Utail))
Vr=old.add(Vr,(-Eerr,Eerr));Vi=old.add(Vi,(-Eerr,Eerr))

def short(a,n=15):
 return old.fmt(a,n)
# ensure agreement with existing non-certified high-order Duffy static self regular number
numerical=complex(.0021999791359990192,.004073202179524787)
result=complex(float((Vr[0]+Vr[1])/2),float((Vi[0]+Vi[1])/2))
print('CERTIFIED STATIC REGULAR PANEL',short(Vr,18),short(Vi,18),'numeric',numerical,'diff',abs(result-numerical),flush=True)
assert abs(result-numerical)<5e-7,('mismatch',result,numerical)
out={'claim':'full original 14x10 complex polynomial integrated over the one self-panel against the regularized static azimuthal TE0 Green kernel H, with certified interval','jmax_elliptic':JMAX,'umax_binomial':UMAX,'rigorous_interval_V_m':{'Re':old.fmt(Vr,24),'Im':old.fmt(Vi,24)},'center_diagnostic_V_m':{'Re':result.real,'Im':result.imag},'rigorous_error_bound_lt_V_m':'6.1e-22','certified_rational_error_upper':str(Eerr),'sup_q_bound':str(q_bound),'sup_u_bound':str(u_bound),'Ktail_bound':str(Ktail),'Taylor_u_integrated_bound':str(Utail),'polynomial_source_sha256':hashlib.sha256(old.SOURCE.read_bytes()).hexdigest(),'method':'K(1-q) complementary series with exact rational harmonic coefficients; two simultaneous expansions in q and u, power/logarithmic bivariate polynomial moments, exact binary64 source coefficients and certified rational pi, log, arctan enclosures','caveat':'single self-panel only; static other cells, outgoing cosine, other modal components and whole 27-mode residual remain uncertified','runtime_seconds':time.monotonic()-T0}
(HERE/'R78_CERTIFIED_STATIC_SELF_PANEL.json').write_text(json.dumps(out,indent=2)+'\n')
print('R78 SAVED',HERE/'R78_CERTIFIED_STATIC_SELF_PANEL.json')
