#!/usr/bin/env python3
"""Exact rational outward bounds for cylinder Fourier moments at lattice differences.
Not a certification of full large-array residuals. No external solver."""
from fractions import Fraction as F
from pathlib import Path
import math,json
O=Path(__file__).resolve().parents[1]/'results'
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):
 q=[x*y for x in a for y in b];return min(q),max(q)
def sc(a,b):return mul(a,(b,b))
def atan_iv(x,N=36):
 s=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(N)),F(0));t=(-1)**N*x**(2*N+1)/F(2*N+1);return min(s,s+t),max(s,s+t)
pi=add(sc(atan_iv(F(1,5)),F(16)),sc(atan_iv(F(1,239)),F(-4)))
assert F('3.14159265358979')<pi[0]<pi[1]<F('3.14159265358980')
def sinpi(r):
 # reduce rational phase exactly before evaluating Taylor polynomials
 r=r-2*((r+1)//2);x=sc(pi,r);s=(F(0),F(0));N=34
 for j in range(N):s=add(s,sc(pow_iv(x,2*j+1),F((-1)**j,math.factorial(2*j+1))))
 rem=max(map(abs,x))**(2*N+1)/math.factorial(2*N+1);return s[0]-rem,s[1]+rem
def pow_iv(x,n):
 if n==0:return F(1),F(1)
 if n%2:return x[0]**n,x[1]**n
 return (F(0) if x[0]<=0<=x[1] else min(x[0]**n,x[1]**n),max(x[0]**n,x[1]**n))
def div(a,b):assert b[0]*b[1]>0;return mul(a,(1/b[1],1/b[0]))
def sincpi(r):return (F(1),F(1)) if not r else div(sinpi(r),sc(pi,r))
def radial(m,v):
 # v = rho^2 a^2 / 4 >=0, interval; bound omitted absolute sum after J terms
 assert v[0]>=0;J=1
 while v[1]/(J+1)**2>=F(1,2) or v[1]**J/F(math.factorial(J)**2*(2*m+2*J+2))>F(1,10**30):J+=1
 s=(F(0),F(0))
 for j in range(J):s=add(s,sc(pow_iv(v,j),F((-1)**j,math.factorial(j)**2*(2*m+2*j+2))))
 t=v[1]**J/F(math.factorial(J)**2*(2*m+2*J+2))/(1-v[1]/(J+1)**2);return s[0]-t,s[1]+t,J

def moment(m,n,a,L,T):
 v=sc(pow_iv(pi,2),(a/T)**2*(n[0]**2+n[1]**2));lo,hi,J=radial(m,v);iv=mul(sc(pi,2*a*a*L),mul((lo,hi),sincpi(F(n[2])*L/T)));return iv,J
# nonzero and zero moments, including actual two-band carrier separation
cases=[]
for a,L,T,label in [(F('.025'),F('.01'),F('.104'),'RF'),(F('.0005'),F('.01'),F('.0202'),'optical')]:
 for m in range(3):
  v,J=moment(m,(0,0,0),a,L,T);exact=sc(pi,a*a*L/F(m+1));assert v[0]<=exact[0]<=exact[1]<=v[1];cases.append({'model':label,'m':m,'n':[0,0,0],'lower':float(v[0]),'upper':float(v[1]),'terms':J})
 for n in [(2,3,4),(16,10,0),(0,0,51795)]:
  v,J=moment(1,n,a,L,T);vn,Jn=moment(1,tuple(-q for q in n),a,L,T);assert v[0]<=vn[1] and vn[0]<=v[1];cases.append({'model':label,'m':1,'n':n,'lower':float(v[0]),'upper':float(v[1]),'width_upper_diagnostic':float(v[1]-v[0]),'terms':J})
# optical selected bands H=12, center separation 51795. W cross-block bound.
gap=51795-24;cross=F(25)/(pi[0]*gap);assert cross<F('0.000154')
result={'scope':'Exact rational interval arithmetic for selected lattice cylinder moments and the two-band axial coupling upper; decimal summaries are diagnostic, not directed floats. Large-array quadratic residual not evaluated.','cases':cases,'selected_25x25_axial_cross_band_operator_strict_upper':'0.000154','minimum_lattice_gap':gap,'zero_and_even_symmetry_tests_pass':True}
(O/'R108_MOMENT_TESTS.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
