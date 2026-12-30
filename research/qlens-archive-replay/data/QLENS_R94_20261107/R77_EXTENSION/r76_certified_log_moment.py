#!/usr/bin/env python3
"""R76: exact dyadic Chebyshev data + rational interval arctan/log/pi.
Reproduces the explicitly subtracted logarithmic contribution on one original
R74 TE0 collision panel. This is *not* an enclosure of the full Green integral.
"""
import json,hashlib,sys
from fractions import Fraction as Q
from decimal import Decimal,getcontext
from pathlib import Path
import numpy as np

BASE=Path(__file__).resolve().parent
SOURCE=BASE/'source'/'QLENS_R75_20261105'/'R75_EXTENSION'/'R74_EXTENSION'/'R74_TE0_14x10_SOLUTION.npz'
assert SOURCE.exists(),SOURCE

def add(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[1],-x[0]
def sub(x,y):return add(x,neg(y))
def mul(x,y):
 a=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]]
 return min(a),max(a)
def exact(x):return x,x
def scale(x,a):return mul(x,exact(a))

def atanh_log_for_x(x,N=100):
 assert x>=1, x
 y=(x-1)/(x+1)
 assert Q(0)<=y<Q(1,2),y
 out=Q(0);z=y; ys=y*y
 for n in range(N):
  out+=2*z/Q(2*n+1)
  z*=ys
 tail=2*z/(Q(2*N+1)*(1-ys))
 return out,out+tail

def atan_interval(x,N=180):
 assert 0<x<1
 s=Q(0);z=x;y2=x*x
 for n in range(N):
  s+=(1 if n%2==0 else -1)*z/Q(2*n+1)
  z*=y2
 next_term=z/Q(2*N+1)
 return (s,s+next_term) if N%2==0 else (s-next_term,s)

N=100
log2=atanh_log_for_x(Q(2),N)
# Machin formula, exact rational truncation bounds.
pi=sub(scale(atan_interval(Q(1,5),100),16),scale(atan_interval(Q(1,239),35),4))

a=Q(1,40);L=Q(1,100);f=Q(30000000000);c=Q(299792458)
hr=a/Q(28);hz=L/Q(20);ell=a
r0=Q(13,28)*a;z0=Q(-1,2000)
r_x=2*Q(13,28)**2-1;z_x=Q(-1,10)
assert hr==Q(1,1120) and hz==Q(1,2000)
x=ell**2/(hr**2+hz**2)
# x = 2^9 * q, q in (1,2).
assert 1<x/(Q(2)**9)<2
logx=add(scale(log2,9),atanh_log_for_x(x/(Q(2)**9),N))
angle=atan_interval(hz/hr,100)
# J = int_Q log(ell/rho) ds dt, exact formula for a center panel.
# 4hb (0.5 log x + 3/2) - 2 (h^2-b^2) atan(b/h) - pi b^2
J=sub(sub(scale(add(scale(logx,Q(1,2)),exact(Q(3,2))),4*hr*hz),scale(angle,2*(hr*hr-hz*hz))),scale(pi,hz*hz))
assert J[0]>0

arr=np.load(SOURCE)['E_phi'];assert arr.shape==(14,10)
def Ts(t,n):
 out=[Q(1),t]
 while len(out)<n:out.append(2*t*out[-1]-out[-2])
 return out[:n]
t1=Ts(r_x,14);t2=Ts(z_x,10)
E_r=Q(0);E_i=Q(0)
for i in range(14):
 for j in range(10):
  coeff=Q(13,28)*t1[i]*t2[j]
  E_r+=Q(float(arr[i,j].real))*coeff
  E_i+=Q(float(arr[i,j].imag))*coeff
# chi = -1/2 (r/a)^2 / (1+3i/100)
q=Q(-1,2)*Q(13,28)**2;d=1+Q(3,100)**2
chi_r=q/d;chi_i=-q*Q(3,100)/d
P_r=chi_r*E_r-chi_i*E_i
P_i=chi_r*E_i+chi_i*E_r
# singular contribution: (k^2/(4pi)) * 2 P(r0,z0) J = 2 pi (f/c)^2 P J
fact=scale(mul(pi,J),2*(f/c)**2)
S_r=scale(fact,P_r);S_i=scale(fact,P_i)

def d(q,places=55):
 getcontext().prec=places
 return str(Decimal(q.numerator)/Decimal(q.denominator))
def fmt(x, places=70):
    # Exact outward conversion of the internal Fraction interval.
    scale10=10**places
    lo=x[0].numerator*scale10//x[0].denominator
    hi=-((-x[1].numerator*scale10)//x[1].denominator)
    def fixed(n):
        sign='-' if n<0 else ''
        v=abs(n)
        return sign+str(v//scale10)+'.'+str(v%scale10).zfill(places)
    assert Q(lo,scale10)<=x[0]<=x[1]<=Q(hi,scale10)
    return [fixed(lo), fixed(hi)]

# independent closed-form validation in high precision (not part of the proof).
import mpmath as mp
mp.mp.dps=65
h=mp.mpf(hr.numerator)/hr.denominator;b=mp.mpf(hz.numerator)/hz.denominator;le=mp.mpf(ell.numerator)/ell.denominator
F=h*b*mp.log(mp.sqrt(h*h+b*b))-mp.mpf(3)/2*h*b+h*h/2*mp.atan(b/h)+b*b/2*mp.atan(h/b)
J_mp=4*h*b*mp.log(le)-4*F
assert mp.mpf(d(J[0])) < J_mp < mp.mpf(d(J[1]))

out={'claim':'exactly integrated panel-log singular component of R75 frozen TE0, not the full Maxwell panel integral',
'field_npz_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
'physical_geometry':{'a_m':'1/40','L_m':'1/100','r0_over_a':'13/28','z0_m':'-1/2000','panel_half_radial_m':str(hr),'panel_half_axial_m':str(hz),'log_reference_length_ell_m':'1/40','frequency_Hz':int(f),'c_m_s':int(c)},
'log_moment_J_m2_interval':fmt(J),
'complex_E_center':{'Re':d(E_r),'Im':d(E_i)},
'complex_chi_center':{'Re':d(chi_r),'Im':d(chi_i)},
'complex_P_center':{'Re':d(P_r),'Im':d(P_i)},
'certified_singular_piece_E_V_m_interval':{'Re':fmt(S_r),'Im':fmt(S_i)},
'pi_interval':fmt(pi),'ln_x_interval':fmt(logx),'atan_14_over_25_interval':fmt(angle),
'nonzero_singular_piece':bool(S_r[1]<0 and S_i[1]<0),
'remainder': 'Neither the continuous panel remainder nor the other panels/dynamic terms are interval-enclosed by this local moment.',
'mathematical_verification':'Fractions for input and truncated alternating arctan series, positive-log artanh series with explicit geometric tail; independently evaluated mpmath F formula.'}
path=BASE/'R76_CERTIFIED_LOCAL_LOG_MOMENT.json';path.write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
print('panel log moment J:',fmt(J))
print('S_r:',fmt(S_r))
print('S_i:',fmt(S_i))
print('widths=',float(J[1]-J[0]),float(S_r[1]-S_r[0]),float(S_i[1]-S_i[0]))
print('certificate=',path)
