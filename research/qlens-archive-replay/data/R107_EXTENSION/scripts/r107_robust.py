"""Exact power and rational geometric checks for the RF family."""
from fractions import Fraction as F
from pathlib import Path
import json,math
OUT=Path(__file__).resolve().parents[1]/'results'
# R105 V norm <18, same k and exact R105 embedding for the entire R41 box.
a,L,b,d=map(F,['0.02525','0.01010','0.525','0.027']);R=F('0.052')
assert 4*a*a+L*L<R*R
w=b/d; assert w==F(175,9)
assert 1+1/d**2<38**2
M=388; assert 38+18*w==M
# zero start; norm of projected source <= 1 after C normalization
# Compare powers by integer cross multiplication, no logarithms in proof.
def min_degree(M,t):
 def good(n):return 2*t.denominator*(M-1)**n<t.numerator*(M+1)**n
 lo=0;hi=1
 while not good(hi):hi*=2
 while hi-lo>1:
  m=(hi+lo)//2
  if good(m):hi=m
  else:lo=m
 assert good(hi) and not good(hi-1);return hi
n=2600;cap=F(31,10**7)
assert 2*cap.denominator*(M-1)**n<cap.numerator*(M+1)**n
# Reproduce the R41 bounds using independent Machin bracket and factorial energy sums.
def atan_iv(x,N=30):
 s=sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(N));t=(-1)**N*x**(2*N+1)/F(2*N+1);return min(s,s+t),max(s,s+t)
u,v=atan_iv(F(1,5));p,q=atan_iv(F(1,239));pl,pu=16*u-4*q,16*v-4*p
plo,phi=F('3.14159265358979'),F('3.14159265358980');assert plo<pl<pu<phi
k=2*30_000_000_000*phi/299792458;alpha=F('0.303');x=k*alpha*a
cmax=phi*a*a*L*b/(2*d);dist=F('0.0095');kn=cmax/(4*plo*dist)*(k*k+2*k/dist+2/dist**2);kf=k*k*cmax/(4*plo)
def en(j):return F(2,j+2)*(x/2)**(2*j)/math.factorial(j)**2
m=14;qr=(x/(2*(m+3)))**2;tail2=en(m)+en(m+1)+2*en(m+2)/(1-qr);tail=F(890481,10**12);assert tail2<tail**2
near=F('0.003616');far=F('0.00002470');assert kn*(cap+tail)<near and kf*(cap+tail)<far
# Nominal zero-start exact operator polynomial: exploit R105 omitted angular tail bound.
Theta=F(11360750,10**12);eta=F(13,10**6);Mr=334
slack=eta**2-Theta**2
assert slack>0
def ok(n):return F(4)*F(Mr-1,Mr+1)**(2*n)<slack
lo=0;hi=4096
assert ok(hi)
while hi-lo>1:
 m=(lo+hi)//2
 if ok(m):hi=m
 else:lo=m
assert ok(hi) and not ok(hi-1)
nomn=2300;nomcap=F('0.00001156');assert Theta**2+4*F(Mr-1,Mr+1)**(2*nomn)<nomcap**2
res={'scope':'Exact continuum operator polynomial, no stored array execution or continuum acceptance','diameter_sq_max':str(4*a*a+L*L),'R_sq':str(R*R),'uniform_B_norm_strict_upper':M,'robust_min_degree_for_retained_10uV':min_degree(M,F(1,100000)),'robust_degree':n,'retained_residual_strict_upper_V_m':str(cap),'angular_tail_strict_upper_V_m':str(tail),'near_scattered_error_strict_upper_V_m':str(near),'far_scattered_error_strict_upper_V':str(far),'nominal_zero_start_min_degree_for_13uV':hi,'nominal_zero_start_degree':nomn,'nominal_total_residual_strict_upper_V_m':str(nomcap),'actual_accepted_array':False}
(OUT/'R107_RF_UNIFORM_CERTIFICATE.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
