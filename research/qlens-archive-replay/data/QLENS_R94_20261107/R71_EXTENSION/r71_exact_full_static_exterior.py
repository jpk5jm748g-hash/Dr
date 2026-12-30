#!/usr/bin/env python3
"""R71 full static Maxwell (pol + div P - surface) finite-T, all 27 actual modes, one external point.
Uses exact rational multipole/moment integration and rigorous remainder envelopes.
Relies on integration by parts (volume charge and surface source combine to Hessian of P).
"""
import math,json,time,hashlib,sys
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import numpy as np
import r71_exact_exterior_static as B
W=Path(__file__).resolve().parent
A=B.A; H=B.H; R0=B.R0; N=16
D=B.E; card=B.n; chi=B.C_CHI
q=F(13,50)

def add(x,y):return B.cplus(x,y)
def mult(x,y):return B.cmul(x,y)
def scale(x,s):return B.cscale(x,s)

def cc(a,b):return (a,b)
@lru_cache(None)
def angl(m,p,s):
 """(1/2pi) int exp(i m phi) cos(phi)^p sin(phi)^s dphi as exact complex pair."""
 assert p>=0 and s>=0
 h=m+p+s
 if h%2: return(F(0),F(0))
 w=h//2
 if w<0 or w>p+s:return(F(0),F(0))
 v=sum(((-1)**b*math.comb(p,w-b)*math.comb(s,b) for b in range(s+1) if 0<=w-b<=p),0)
 z=F(v,2**(p+s))
 if s%4==0:return(z,F(0))
 if s%4==1:return(F(0),-z)
 if s%4==2:return(-z,F(0))
 return(F(0),z)

exps_r=set();exps_z=set()
for l in range(N+1):
 for j in range(l//2+1):
  p=l-2*j
  # p-2+2 derivative with v^2, etc never changes max total degree
  for zextra in range(3):
   for t in range(j+1):
    for e in range(max(0,p-2),p+3):
     exps_r.add(e+2*t+3)
     exps_z.add(zextra+2*(j-t))
RI=B.basis_moments(card['r_knots'],card['r_card_coeff'],F(0),A,exps_r)
ZI=B.basis_moments(card['z_knots'],card['z_card_coeff'],-H,H,exps_z)

@lru_cache(maxsize=None)
def field_moment(m,c,rpow,zpow):
 name={'r':'E_r','phi':'E_phi','z':'E_z'}[c]
 arr=D[name][abs(m)].reshape(10,8)
 zparts=[(sum(B.f(np.real(arr[i,t]))*ZI[zpow][t] for t in range(8)),sum(B.f(np.imag(arr[i,t]))*ZI[zpow][t] for t in range(8))) for i in range(10)]
 moments=(sum(RI[rpow][i]*zparts[i][0] for i in range(10)),sum(RI[rpow][i]*zparts[i][1] for i in range(10)))
 val=mult(chi,moments)
 return scale(val,-1) if (m<0 and c in ('r','z')) else val

@lru_cache(maxsize=None)
def monom(m,axis,p,qsin,zextra,j):
 """angular normalized + dr dz physical moment of u^p v^q z^zextra s^j P_cart_axis."""
 assert p>=0 and qsin>=0 and zextra>=0 and j>=0
 val=(F(0),F(0))
 for t in range(j+1):
  rpow=p+qsin+2*t+3;zpow=zextra+2*(j-t)
  coef=F(math.comb(j,t))
  if axis=='x':
   a=mult(field_moment(m,'r',rpow,zpow),angl(m,p+1,qsin))
   b=mult(field_moment(m,'phi',rpow,zpow),angl(m,p,qsin+1))
   v=add(a,scale(b,-1))
  elif axis=='y':
   a=mult(field_moment(m,'r',rpow,zpow),angl(m,p,qsin+1))
   b=mult(field_moment(m,'phi',rpow,zpow),angl(m,p+1,qsin))
   v=add(a,b)
  else:
   v=mult(field_moment(m,'z',rpow,zpow),angl(m,p,qsin))
  val=add(val,scale(v,coef))
 return val


def atan_bounds(q,terms=28):
 ss=sum(((-1)**j*F(1,(2*j+1)*q**(2*j+1)) for j in range(terms)),F(0))
 nextt=F(1,(2*terms+1)*q**(2*terms+1))
 return (ss,ss+nextt) if terms%2==0 else (ss-nextt,ss)

if __name__=='__main__':
 tic=time.time()
 pol={t:(F(0),F(0)) for t in 'xyz'}
 hess={t:(F(0),F(0)) for t in 'xyz'}
 for l in range(N+1):
  hp={t:(F(0),F(0)) for t in 'xyz'}
  hh={t:(F(0),F(0)) for t in 'xyz'}
  for j in range(l//2+1):
   p=l-2*j
   coeff=F((-1)**j*math.factorial(2*l-2*j),(2**l)*math.factorial(j)*math.factorial(l-j)*math.factorial(l-2*j))
   for m in range(-13,14):
    for a in 'xyz':
     hp[a]=add(hp[a],scale(monom(m,a,p,0,0,j),coeff))
    # x: H_xx P_x + H_xy P_y + H_xz P_z
    hh['x']=add(hh['x'],scale(monom(m,'x',p,0,0,j),coeff*(l+1)*(l+2)))
    if p:
     hh['x']=add(hh['x'],scale(monom(m,'y',p-1,1,0,j),-coeff*(l+2)*p))
     hh['x']=add(hh['x'],scale(monom(m,'z',p-1,0,1,j),-coeff*(l+2)*p))
    # y: H_xy P_x + H_yy P_y + H_yz P_z
    if p:hh['y']=add(hh['y'],scale(monom(m,'x',p-1,1,0,j),-coeff*(l+2)*p))
    hh['y']=add(hh['y'],scale(monom(m,'y',p,0,0,j),-coeff*(l+1+p)))
    if p>1:
     hh['y']=add(hh['y'],scale(monom(m,'y',p-2,2,0,j),coeff*p*(p-1)))
     hh['y']=add(hh['y'],scale(monom(m,'z',p-2,1,1,j),coeff*p*(p-1)))
    # z: H_xz P_x + H_yz P_y + H_zz P_z
    if p:hh['z']=add(hh['z'],scale(monom(m,'x',p-1,0,1,j),-coeff*(l+2)*p))
    if p>1:hh['z']=add(hh['z'],scale(monom(m,'y',p-2,1,1,j),coeff*p*(p-1)))
    hh['z']=add(hh['z'],scale(monom(m,'z',p,0,0,j),-coeff*(l+1+p)))
    if p>1:hh['z']=add(hh['z'],scale(monom(m,'z',p-2,0,2,j),coeff*p*(p-1)))
  for axis in 'xyz':
   pol[axis]=add(pol[axis],scale(hp[axis],R0**(-l-1)))
   hess[axis]=add(hess[axis],scale(hh[axis],R0**(-l-3)))
  if l%4==0:print('l',l,'sec',round(time.time()-tic,2),'mom cache',monom.cache_info(),flush=True)
 # consistency with independent R71 exact polarization computation: polynomial core must equal termwise
 old=json.loads((W/'R71_EXTERIOR_27MODE_FINITE_T_CERTIFICATE.json').read_text())
 a5=atan_bounds(5);a239=atan_bounds(239)
 pi_lo=16*a5[0]-4*a239[1];pi_hi=16*a5[1]-4*a239[0]
 k2lo=(F(2*30_000_000_000,299792458)*pi_lo)**2
 k2hi=(F(2*30_000_000_000,299792458)*pi_hi)**2
 for axis in 'xyz':
  vv=pol[axis];ct=old['component_enclosures_V_m'][axis]['centre']
  assert abs(float(vv[0]*(k2lo+k2hi)/4)-ct[0])<2e-8
  assert abs(float(vv[1]*(k2lo+k2hi)/4)-ct[1])<2e-8
 print('independent full-static code reproduces R71 polarization exact',flush=True)
 # l>N Legendre remainder and Hessian derivative remainder
 C=json.loads((W/'R70_STATIC_GAUSSIAN_TAIL_CERTIFICATE.json').read_text())
 Pmax=F(C['bounds_rational']['P_total'])
 volume_scaled=Pmax*A*A*2*H
 # polynomial truncated polarization tail same as R71
 pol_tail=F(630**2)*volume_scaled/(4*R0)*q**(N+1)/(1-q)
 ratio=q*F(N+4,N+3)**4
 assert ratio<1
 derivative_sum=4*F((N+3)**4)*q**(N+1)/(1-ratio)
 # (3 Pmax Volume)/(4piR0^3) * sum derivative coefficients
 Hess_tail=3*volume_scaled/(4*R0**3)*derivative_sum
 # finite T local difference: full polarization global norm
 gaussian_vol=F(630**2)*Pmax/(4*10**24)
 # finite T Hessian correction on exterior distance d>=R0-a (z=0)
 d=R0-A;T=10**12;u=F(T*T)*d*d
 exp_up=F(math.factorial(8),1)/u**8
 # 1/(4pi)<1/12; 1/sqrt(pi)<3/5
 second_grad_kernel=F(1,12)*exp_up*(F(12,5)*T**3+F(24,5)*T/d**2+F(4)/d**3)
 # each observed Hessian output <= three components × volume Pmax × kernel upper; volume pi a² (2H)<22/7 a² (2H)
 Hess_gauss=3*F(22,7)*volume_scaled*second_grad_kernel
 # all components 2-sided rectangle intervals real/imag
 total_bound=pol_tail+Hess_tail+gaussian_vol+Hess_gauss
 vals={}
 for axis in 'xyz':
  orig=pol[axis];h=hess[axis]
  def lohi(v):
   return (min(v*k2lo/2,v*k2hi/2),max(v*k2lo/2,v*k2hi/2))
  x=lohi(orig[0]);y=lohi(orig[1]);
  x=(x[0]+h[0]/2,x[1]+h[0]/2)
  y=(y[0]+h[1]/2,y[1]+h[1]/2)
  vals[axis]={'real_center':float((x[0]+x[1])/2),'imag_center':float((y[0]+y[1])/2),'rectangle_real_exact_rational':[str(x[0]-total_bound),str(x[1]+total_bound)],'rectangle_imag_exact_rational':[str(y[0]-total_bound),str(y[1]+total_bound)],'absolute_radius_bound':float(total_bound),'max_interval_decimal':[float(x[0]-total_bound),float(x[1]+total_bound),float(y[0]-total_bound),float(y[1]+total_bound)]}
 report={'scope':'All 27 stored modes, full static Maxwell (k^2 G0,T P plus grad G0,T divP minus grad G0,T surface charge), at EXTERNAL x=(0.1,0,0)m','frozen_modes':27,'actual_finite_T':10**12,'mathematical_identity':'static volume charge and surface charge combine by integration by parts into Hessian(G0,T*P), since stored P=chi E has continuous spline traces and the observation lies outside D','exact_source_polynomial_moments':True,'exact_azimuthal_Fourier_moments':True,'exact_rational_legendre_coefficients':True,'k2_interval_Machin_rational':True,'Legendre_order':N,'q_majorant':str(q),'certified_bounds_V_m':{'polarization_Legendre_truncation':str(pol_tail),'Hessian_Legendre_truncation':str(Hess_tail),'polarization_Gaussian_difference':str(gaussian_vol),'Hessian_Gaussian_difference':str(Hess_gauss),'overall_per_complex_component_absolute_bound':str(total_bound)},'static_field_component_intervals_V_m':vals,'current_limitation':'This does not evaluate outgoing Helmholtz dynamic term, and does not certify internal 27-modal residual or global weighted norm; one external observation point only.','input_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [W/'R70_FROZEN_R67_ALL_MODES.npz',W/'R70_FROZEN_R69_CARDINAL_SPLINES.npz']},'diagnostic_runtime':time.time()-tic,'poly_cache':str(monom.cache_info())}
 path=W/'R71_FULL_STATIC_27MODE_FINITE_T_CERTIFICATE.json';path.write_text(json.dumps(report,indent=2)+'\n')
 print('CLOSED finite-T FULL STATIC at EXTERIOR point, bounds',float(pol_tail),float(Hess_tail),float(gaussian_vol),float(Hess_gauss),float(total_bound),flush=True)
 for axis,v in vals.items(): print(axis,v['real_center'],v['imag_center'],'radius',v['absolute_radius_bound'],flush=True)
