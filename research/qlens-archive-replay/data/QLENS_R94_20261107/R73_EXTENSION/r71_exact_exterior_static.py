#!/usr/bin/env python3
"""Exact rational 27-mode full-vector static Gaussian-regularized volume polarization integral
at x=(0.1m,0,0), with separately certified Legendre and Gaussian-tail errors.
Uses genuine stored R70 splines and R67 electric-field coefficients. All polynomial
integrals in source r,z, and Fourier angular moments are exact rational.
"""
import json, hashlib, time, math, sys
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from functools import lru_cache
W=Path(__file__).resolve().parent
A=F(1,40); H=F(1,200); R0=F(1,10); N=20
INPUT=W/'R70_FROZEN_R67_ALL_MODES.npz'; SPL=W/'R70_FROZEN_R69_CARDINAL_SPLINES.npz'
E=np.load(INPUT,allow_pickle=False); n=np.load(SPL,allow_pickle=False)
J=F(0); O=F(1)
C_CHI=(-F(800)*F(10000,10009),F(800)*F(300,10009))

def f(x):return F.from_float(float(x))
def pair(x):return(f(np.real(x)),f(np.imag(x)))
def cmul(a,b):return(a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def cplus(a,b):return(a[0]+b[0],a[1]+b[1])
def cscale(a,k):return(a[0]*k,a[1]*k)
def cint(nm,m):
 if abs(m)>nm or (nm+m)%2: return F(0)
 return F(math.comb(nm,(nm+m)//2),2**nm)
def sint(nm,m):
 # integral e^(i m phi)cos^nm(phi)sin(phi) dphi/(2pi) = i * imag coeff
 return -F(1,2)*(cint(nm,m+1)-cint(nm,m-1))

def segment_coeffs(knots, c, left, right):
 """return exact polynomial on each cardinal-spline interval."""
 ks=list(map(f,knots)); edges=[left]+ks+[right]; segs=[]
 for j in range(len(edges)-1):
  i=max(0,min(len(ks)-2,j-1)); anchor=ks[i]
  segs.append((edges[j],edges[j+1],anchor,i))
 return segs

def basis_moments(knots,coeff,left,right,exponents):
 ks=np.asarray(knots); mat=np.asarray(coeff)
 ret={}; segments=segment_coeffs(ks,mat,left,right)
 for power in sorted(exponents):
  vals=[F(0) for _ in range(mat.shape[2])]
  for lo,hi,anchor,idx in segments:
   if lo>=hi: raise RuntimeError('bad interval')
   polint=[]
   for degree in range(4):
    polint.append(sum((F(math.comb(degree,j))*(-anchor)**(degree-j)*(hi**(power+j+1)-lo**(power+j+1))/F(power+j+1)) for j in range(degree+1)))
   for base in range(len(vals)):
    vals[base]+=sum(f(mat[3-degree,idx,base])*polint[degree] for degree in range(4))
  ret[power]=vals
 return ret

if __name__=='__main__':
 tic=time.time()
 # Determine every exponent required by H_l for l<=20
 exponents_r=set();exponents_z=set();terms=[]
 for l in range(N+1):
  for j in range(l//2+1):
   p=l-2*j
   coeff=F((-1)**j*math.factorial(2*l-2*j), (2**l)*math.factorial(j)*math.factorial(l-j)*math.factorial(l-2*j))
   for t in range(j+1):
    rn=p+2*t+3  # r measure (1), susceptibility r^2 (2)
    zn=2*(j-t)
    exponents_r.add(rn);exponents_z.add(zn)
    terms.append((l,p,coeff*math.comb(j,t),rn,zn))
 print('terms',len(terms),'r',len(exponents_r),'z',len(exponents_z),flush=True)
 Ir=basis_moments(n['r_knots'],n['r_card_coeff'],F(0),A,exponents_r)
 Iz=basis_moments(n['z_knots'],n['z_card_coeff'],-H,H,exponents_z)
 print('exact basis moments completed',round(time.time()-tic,2),flush=True)
 # Exact complex moments split rational real imag. Positive and negative modes reconstruct.
 Mcache={}
 def moment(m,component,rn,zn):
  am=abs(m); key=(am,component,rn,zn)
  if key not in Mcache:
   arr=E[component][am].reshape(10,8)
   zz=[(sum((f(np.real(arr[i,j]))*Iz[zn][j] for j in range(8)),F(0)),sum((f(np.imag(arr[i,j]))*Iz[zn][j] for j in range(8)),F(0))) for i in range(10)]
   v=(sum(Ir[rn][i]*zz[i][0] for i in range(10)),sum(Ir[rn][i]*zz[i][1] for i in range(10)))
   Mcache[key]=cmul(C_CHI,v)
  ret=Mcache[key]
  if m<0 and component in ('E_r','E_z'): return cscale(ret,-1)
  return ret
 # G_0 volume field integral k^2 G_0 P; after exact phi integration k^2/(2R0) sum_l (1/R0^l)*moments
 components={z:(F(0),F(0)) for z in ['x','y','z']}
 rows=[]
 for l in range(N+1):
  sums={z:(F(0),F(0)) for z in components}
  for (ell,p,coeff,rn,zn) in terms:
   if ell!=l:continue
   for m in range(-13,14):
    c1=cint(p+1,m);s1=sint(p,m);c0=cint(p,m)
    # p_r*cos(phi)-p_phi*sin(phi)
    if c1:
     sums['x']=cplus(sums['x'],cscale(moment(m,'E_r',rn,zn),coeff*c1))
     sums['y']=cplus(sums['y'],cscale(moment(m,'E_phi',rn,zn),coeff*c1))
    if s1:
     # sin angular term i*s1
     pr=moment(m,'E_r',rn,zn); pf=moment(m,'E_phi',rn,zn)
     sums['x']=cplus(sums['x'],cscale((-pf[1],pf[0]),-coeff*s1))
     sums['y']=cplus(sums['y'],cscale((-pr[1],pr[0]),coeff*s1))
    if c0:
     sums['z']=cplus(sums['z'],cscale(moment(m,'E_z',rn,zn),coeff*c0))
  for a in components:
   components[a]=cplus(components[a],cscale(sums[a],R0**(-l-1)))
  rows.append({'degree':l,'partial_units_without_k2_over2':{a:[float(v[0]),float(v[1])] for a,v in components.items()}, 'term_magnitude':{a:float(abs(sums[a][0])+abs(sums[a][1])) *float(R0)**(-l-1) for a in sums}})
  if l%4==0: print('degree',l,'t',round(time.time()-tic,2),'cache',len(Mcache),flush=True)
 # k^2/2 multiplier, angular integration already incorporated: static E = k^2/2 * components
 # exact bounds on pi using Machin arctan alternating series
 def atan_bounds(q,terms=28):
  ss=sum(((-1)**j*F(1,(2*j+1)*q**(2*j+1)) for j in range(terms)),F(0))
  nextt=F(1,(2*terms+1)*q**(2*terms+1))
  return (ss,ss+nextt) if terms%2==0 else (ss-nextt,ss)
 a5=atan_bounds(5);a239=atan_bounds(239)
 pi_bounds=(16*a5[0]-4*a239[1],16*a5[1]-4*a239[0])
 assert F(3141592,1000000)<pi_bounds[0]<pi_bounds[1]<F(3141593,1000000)
 K0=F(2*30_000_000_000,299_792_458)
 K2lo=(K0*pi_bounds[0])**2;K2hi=(K0*pi_bounds[1])**2
 # error on (1/(4pi))*full volume Legendre series, phi cancellation gives k^2/2 exact.
 # use rigorous q>= max |y|/R0: sqrt((.025)^2+(.005)^2)/.1 = sqrt(26)/20 < 13/50
 q=F(13,50);assert A*A+H*H < (q*R0)**2
 Pbound=F(71621418305,10**10) # R70 P_total exactly 7.1621418305
 # use R70 rational P_total for safety
 cert=json.loads((W/'R70_STATIC_GAUSSIAN_TAIL_CERTIFICATE.json').read_text())
 Pbound=F(cert['bounds_rational']['P_total'])
 tail=F(630**2,1) * Pbound * A*A*H*2 / (4*R0) * q**(N+1)/(1-q) # L=2H
 # tail R70: < 7.11e-19 for k2 P only. Use Pbound global.
 gausstail=F(630**2,4*10**24)*Pbound
 # exact bound on extra round pi*k. For each component monotonic sign
 outvals={};
 for axis,v in components.items():
  def mmultip(x):return (min(x*K2lo/2,x*K2hi/2), max(x*K2lo/2,x*K2hi/2))
  xi=mmultip(v[0]); yi=mmultip(v[1]);
  b=tail+gausstail
  outvals[axis]={'real_interval':[float(xi[0]-b),float(xi[1]+b)],'imag_interval':[float(yi[0]-b),float(yi[1]+b)],'real_interval_exact_rational':[str(xi[0]-b),str(xi[1]+b)],'imag_interval_exact_rational':[str(yi[0]-b),str(yi[1]+b)],'centre':[float((xi[0]+xi[1])/2),float((yi[0]+yi[1])/2)],'total_absolute_error_upper':float(b)}
 # independent float diagnostic: cannot use for proof
 results={'claim':'rigorous static regularized k^2 G_0,T * P at exterior point x=(0.1m,0,0), ALL 27 physical stored R67 modes','parameters':{'T':'1e12 m^-1','observer_xyz_m':['1/10','0','0'],'source_cylinder_a':'1/40','source_cylinder_height':'1/100','number_modes':27,'Legendre_max_degree':N,'q_upper_for_sources':'13/50'},'inputs_sha256':{str(p.name):hashlib.sha256(p.read_bytes()).hexdigest() for p in [INPUT,SPL]},'exact_basis_moments':True,'exact_fourier_angular_moments':True,'exact_complex_frozen_source_coefficients':True,'Pi_Machin_rational_enclosure':True,'polynomial_moments_count':len(Mcache),'Legendre_truncation_error_bound_V_m':str(tail),'Gaussian_kernel_tail_error_bound_V_m':str(gausstail),'component_enclosures_V_m':outvals,'notes':'Volume polarization k^2 G0,T only. No volume charge, surface charge, dynamic Helmholtz, interior weighted norm, or continuum residual certification. External observer.'}
 (W/'R71_EXTERIOR_27MODE_FINITE_T_CERTIFICATE.json').write_text(json.dumps(results,ensure_ascii=False,indent=2)+'\n')
 (W/'R71_LEGENDRE_CONVERGENCE.json').write_text(json.dumps(rows,indent=2)+'\n')
 print('CLOSED: exact source moments, exterior static finite-T G0 volume polarization',flush=True)
 print('bounds',float(tail),float(gausstail), 'seconds',round(time.time()-tic,2),flush=True)
 for axis in outvals:print(axis,outvals[axis],flush=True)
