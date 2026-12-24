# Rigorous enclosure of the R9 bilayer earth-port efficiencies (Table 11) of the Wardenclyffe study.
# Pure Python: exact rationals with outward rounding to P significant bits.
from fractions import Fraction as Fr
from math import isqrt, factorial
import sys
P=320
def _rd(v,up):
    if v==0: return Fr(0)
    neg=v<0; w=-v if neg else v
    e=w.numerator.bit_length()-w.denominator.bit_length()
    sh=P-e
    num=w.numerator<<sh if sh>=0 else w.numerator
    den=w.denominator if sh>=0 else w.denominator<<(-sh)
    m,r=divmod(num,den)
    if r and (up!=neg): m+=1
    res=Fr(m,1)*(Fr(2)**(-sh)) if True else None
    return -res if neg else res
class I:
    __slots__=('lo','hi')
    def __init__(s,lo,hi=None):
        if hi is None: hi=lo
        s.lo=_rd(Fr(lo),False); s.hi=_rd(Fr(hi),True)
    def __add__(s,o):
        o=o if isinstance(o,I) else I(o); return I(s.lo+o.lo,s.hi+o.hi)
    __radd__=__add__
    def __neg__(s): return I(-s.hi,-s.lo)
    def __sub__(s,o):
        o=o if isinstance(o,I) else I(o); return I(s.lo-o.hi,s.hi-o.lo)
    def __rsub__(s,o): return I(o)-s
    def __mul__(s,o):
        o=o if isinstance(o,I) else I(o)
        p=[s.lo*o.lo,s.lo*o.hi,s.hi*o.lo,s.hi*o.hi]; return I(min(p),max(p))
    __rmul__=__mul__
    def __truediv__(s,o):
        o=o if isinstance(o,I) else I(o)
        assert o.lo>0 or o.hi<0
        return s*I(1/o.hi,1/o.lo) if o.lo>0 else s*I(1/o.hi,1/o.lo)
    def __rtruediv__(s,o): return I(o)/s
    def sqrt(s):
        assert s.lo>=0
        S=2**(2*P)
        lo=Fr(isqrt(int(s.lo*S*S)),S) if s.lo>0 else Fr(0)
        hi=Fr(isqrt(int(s.hi*S*S)+1)+1,S)
        return I(lo,hi)
    def __repr__(s): return '[%.17g, %.17g]'%(float(s.lo),float(s.hi))
def hull(a,b): return I(min(a.lo,b.lo),max(a.hi,b.hi))
PI=I(Fr('3.14159265358979323846264338327950288'),Fr('3.14159265358979323846264338327950289'))
def expneg(x):
    # e^{-x}, x>=0 rational
    x=Fr(x); m=0
    while x/2**m>Fr(1,2): m+=1
    y=x/2**m
    # e^{-y}=sum_{k<K}(-y)^k/k! + R, |R|<=y^K/K!
    s=I(0); t=Fr(1); K=60
    for k in range(K):
        s=s+I(t); t=t*(-y)/(k+1)
    R=abs(t)
    v=I(s.lo-R,s.hi+R)
    for _ in range(m): v=v*v
    return v
