"""Exact rational enclosure of the root X* of Eq. (44), Chapter 19.12:
f(X) = (X+1) ln(c X/(X+1)) - ln X - LR2,  c = 286/100,  LR2 = ln(28585/10^4 * 10^123).
Only integer/rational arithmetic; every logarithm is enclosed by a two-sided atanh-series bound."""
from fractions import Fraction as F
import sys
def atanh_enc(z,N=60):
    # z rational, |z|<1/2 ; returns (lo,hi) with lo<=atanh z<=hi
    s=F(0);p=z
    for n in range(N):s+=p/(2*n+1);p*=z*z
    r=abs(p)/((2*N+1)*(1-z*z))
    return s-r,s+r
L2=atanh_enc(F(1,3));L2=(2*L2[0],2*L2[1])        # ln 2
def ln_enc(q):
    q=F(q);assert q>0;k=0
    while q>F(3,2):q/=2;k+=1
    while q<F(3,4):q*=2;k-=1
    a,b=atanh_enc((q-1)/(q+1));a,b=2*a,2*b
    if k>=0:return a+k*L2[0],b+k*L2[1]
    return a+k*L2[1],b+k*L2[0]
c=F(286,100);LR2=ln_enc(F(28585,10**4)*10**123)
def f_enc(X):
    X=F(X);u=ln_enc(c*X/(X+1));v=ln_enc(X)
    return (X+1)*u[0]-v[1]-LR2[1],(X+1)*u[1]-v[0]-LR2[0]
lo,hi=F(sys.argv[1]) if len(sys.argv)>1 else F(27575,100),F(sys.argv[2]) if len(sys.argv)>2 else F(27585,100)
print('LR2 in [%.12f, %.12f]'%(float(LR2[0]),float(LR2[1])))
a=f_enc(lo);b=f_enc(hi)
print('f(%s) in [%.3e, %.3e]'%(lo,float(a[0]),float(a[1])))
print('f(%s) in [%.3e, %.3e]'%(hi,float(b[0]),float(b[1])))
# f'(X)=ln(cX/(X+1))>0 for X>1/(c-1); f(0+)=ln c - LR2<0 and f decreasing on (0,1/(c-1)]
assert ln_enc(c)[1]-LR2[0]<0
assert a[1]<0<b[0],'bracket fails'
print('CERTIFIED: unique positive root X* in [%s, %s]; alpha0/beta=2X* in [%s, %s]'%(lo,hi,2*lo,2*hi))
