"""Exact rational functions in several variables, enough for the archived checks that import SymPy.
Written for this verification because no package could be installed. It is not SymPy."""
from fractions import Fraction as F
import math,builtins
def _c(x):
    if isinstance(x,E):return x
    if isinstance(x,str):return Rational(x)
    x=F(x)  # a binary float is an exact dyadic rational
    return E({():x} if x else {})
def _mul(p,q):
    o={}
    for a,x in p.items():
        for b,y in q.items():
            d=dict(a)
            for v,k in b:d[v]=d.get(v,0)+k
            m=tuple(sorted(d.items()));z=o.get(m,0)+x*y
            if z:o[m]=z
            else:o.pop(m,None)
    return o
def _add(p,q,s=1):
    o=dict(p)
    for m,y in q.items():
        z=o.get(m,0)+s*y
        if z:o[m]=z
        else:o.pop(m,None)
    return o
ONE={():F(1)}
class E:
    __slots__=('n','d')
    def __init__(s,n,d=None):
        d=ONE if d is None else d
        if not d:raise ZeroDivisionError
        if len(d)==1 and () in d and d[()]!=1:n={m:c/d[()] for m,c in n.items()};d=ONE
        s.n=n;s.d=d if n else ONE
    def num(s):return not s.n or (set(s.n)=={()} and s.d==ONE)
    def q(s):
        if not s.num():
            t=cancel(s)
            if not t.num():raise TypeError('not a number: '+str(s))
            s=t
        return s.n.get((),F(0))
    def __add__(s,o):
        o=_c(o)
        return E(_add(s.n,o.n),s.d) if s.d==o.d else E(_add(_mul(s.n,o.d),_mul(o.n,s.d)),_mul(s.d,o.d))
    __radd__=__add__
    def __neg__(s):return E({m:-c for m,c in s.n.items()},s.d)
    def __sub__(s,o):return s+-_c(o)
    def __rsub__(s,o):return _c(o)+-s
    def __mul__(s,o):
        if isinstance(o,(Matrix,float)):return NotImplemented if isinstance(o,Matrix) else float(s)*o
        o=_c(o);return E(_mul(s.n,o.n),_mul(s.d,o.d))
    __rmul__=__mul__
    def __truediv__(s,o):o=_c(o);return E(_mul(s.n,o.d),_mul(s.d,o.n))
    def __rtruediv__(s,o):return _c(o)/s
    def __pow__(s,k):
        r=_c(1);k=int(k)
        for _ in range(abs(k)):r=r*s
        return r if k>=0 else 1/r
    def __eq__(s,o):
        try:o=_c(o)
        except Exception:return NotImplemented
        return not _add(_mul(s.n,o.d),_mul(o.n,s.d),-1)
    def __hash__(s):return hash(s.q()) if s.num() else hash(frozenset(s.n.items()))
    def __lt__(s,o):return s.q()<_c(o).q()
    def __le__(s,o):return s.q()<=_c(o).q()
    def __gt__(s,o):return s.q()>_c(o).q()
    def __ge__(s,o):return s.q()>=_c(o).q()
    def __abs__(s):return _c(builtins.abs(s.q()))
    def __float__(s):return float(s.q())
    def __int__(s):return int(s.q())
    def __bool__(s):return bool(s.n)
    def __floordiv__(s,o):return s.q()//_c(o).q()
    @property
    def numerator(s):return s.q().numerator
    @property
    def denominator(s):return s.q().denominator
    p=numerator;q_=denominator
    def as_integer_ratio(s):return s.q().as_integer_ratio()
    def vars(s):return sorted({v for p in(s.n,s.d) for m in p for v,_ in m})
    def subs(s,a,b=None):
        L=a if isinstance(a,dict) else dict(a) if isinstance(a,(list,tuple)) else {a:b};L={_nm(k):_c(v) for k,v in L.items()}
        def ev(p):
            r=_c(0)
            for m,c in p.items():
                t=_c(c)
                for v,k in m:t=t*(L[v]**k if v in L else E({((v,k),):F(1)}))
                r=r+t
            return r
        return ev(s.n)/ev(s.d)
    def diff(s,x):return diff(s,x)
    def expand(s):return s
    def as_expr(s):return s
    def as_numer_denom(s):return E(s.n),E(s.d)
    def __str__(s):
        def f(p):
            if not p:return '0'
            o=''
            for m,c in sorted(p.items(),key=lambda t:-sum(k for _,k in t[0])):
                v='*'.join(a if k==1 else f'{a}**{k}' for a,k in m);a=builtins.abs(c);t=v if v and a==1 else(f'{a}*{v}' if v else str(a));o+=(' - ' if c<0 else ' + ')+t if o else('-' if c<0 else '')+t
            return o
        return f(s.n) if s.d==ONE else f'({f(s.n)})/({f(s.d)})'
    __repr__=__str__
def _nm(k):(m,),=[tuple(k.n)] ;return m[0][0]
def Rational(a,b=1):
    if isinstance(a,E):a=a.q()
    if isinstance(b,E):b=b.q()
    return _c(F(a)/F(b))
Integer=Rational
S=lambda x:_c(x)
def symbols(s,**k):
    import re
    L=[]
    for w in s.replace(',',' ').split():
        m=re.fullmatch(r'(.*?)(\d*):(\d+)',w)
        L+=[m[1]+str(i) for i in range(int(m[2] or 0),int(m[3]))] if m else [w]
    r=[E({((w,1),):F(1)}) for w in L];return r[0] if len(r)==1 else tuple(r)
def _dp(p,v):
    o={}
    for m,c in p.items():
        d=dict(m);k=d.get(v,0)
        if k:
            d[v]=k-1
            if k==1:del d[v]
            o=_add(o,{tuple(sorted(d.items())):c*k})
    return o
def diff(e,x):
    e=_c(e);v=_nm(x);return E(_add(_mul(_dp(e.n,v),e.d),_mul(e.n,_dp(e.d,v)),-1),_mul(e.d,e.d)) if e.d!=ONE else E(_dp(e.n,v))
def integrate(e,l):
    e=_c(e);x,a,b=l;v=_nm(x);assert e.d==ONE or not any(v==w for m in e.d for w,_ in m)
    o={}
    for m,c in e.n.items():
        d=dict(m);k=d.get(v,0)+1;d[v]=k;o=_add(o,{tuple(sorted(d.items())):c/k})
    A=E(o,e.d);return A.subs(x,b)-A.subs(x,a)
expand=lambda e:_c(e)
simplify=together=factor=lambda e:_c(e)
def _uni(p):
    v={w for m in p for w,_ in m};assert len(v)<=1;v=next(iter(v),None);n=max([m[0][1] if m else 0 for m in p] or [0]);a=[F(0)]*(n+1)
    for m,c in p.items():a[m[0][1] if m else 0]=c
    return a,v
def _dm(a,b):
    a=a[:];q=[F(0)]*builtins.max(1,len(a)-len(b)+1)
    while len(a)>=len(b) and any(a):
        k=len(a)-len(b);c=a[-1]/b[-1];q[k]=c
        for i,x in enumerate(b):a[i+k]-=c*x
        a.pop()
    while a and a[-1]==0:a.pop()
    return q,a
def _mk(a,v):return E({(((v,i),) if i else ()):c for i,c in enumerate(a) if c})
def cancel(e):
    e=_c(e)
    if e.d==ONE or not e.n:return e
    a,v=_uni(e.n);b,w=_uni(e.d);v=v or w;p,q=a,b
    while q:p,q=q,_dm(p,q)[1]
    return _mk(_dm(a,p)[0],v)/_mk(_dm(b,p)[0],v)
def rem(a,b,x):p,v=_uni(_c(a).n);q,w=_uni(_c(b).n);return _mk(_dm(p,q)[1],v or w)
def floor(x):return _c(math.floor(_c(x).q()))
class Matrix:
    def __init__(s,*a):
        if len(a)==3 and callable(a[2]):s.a=[[_c(a[2](i,j)) for j in range(a[1])] for i in range(a[0])]
        elif len(a)==3:v=list(a[2]);s.a=[[_c(v[i*a[1]+j]) for j in range(a[1])] for i in range(a[0])]
        else:
            L=a[0].a if isinstance(a[0],Matrix) else list(a[0]);s.a=[[_c(x) for x in (r if isinstance(r,(list,tuple)) else [r])] for r in L]
        s.rows=len(s.a);s.cols=len(s.a[0]) if s.a else 0;s.shape=(s.rows,s.cols)
    def __iter__(s):return (x for r in s.a for x in r)
    def __len__(s):return s.rows*s.cols
    def __getitem__(s,k):
        if isinstance(k,tuple):
            i,j=k
            if isinstance(i,slice) or isinstance(j,slice):
                R=s.a[i] if isinstance(i,slice) else [s.a[i]];return Matrix([r[j] if isinstance(j,slice) else [r[j]] for r in R])
            return s.a[i][j]
        return list(s)[k]
    def __setitem__(s,k,v):s.a[k[0]][k[1]]=_c(v)
    def __array__(s,dtype=None,copy=None):
        import numpy as np
        return np.array([[x if dtype is None else float(x) for x in r] for r in s.a],dtype=object if dtype is None else dtype)
    def row(s,i):return Matrix([s.a[i]])
    def col(s,j):return Matrix([[r[j]] for r in s.a])
    def __add__(s,o):return Matrix([[x+y for x,y in zip(a,b)] for a,b in zip(s.a,o.a)])
    def __sub__(s,o):return Matrix([[x-y for x,y in zip(a,b)] for a,b in zip(s.a,o.a)])
    def __neg__(s):return s*-1
    def __mul__(s,o):
        if not isinstance(o,Matrix):o=_c(o);return Matrix([[x*o for x in r] for r in s.a])
        assert s.cols==o.rows
        if all(x.num() for x in s) and all(x.num() for x in o):
            A=[[x.q() for x in r] for r in s.a];B=[[x.q() for x in c] for c in zip(*o.a)];return Matrix([[sum(x*y for x,y in zip(r,c) if x and y) for c in B] for r in A])
        return Matrix([[sum((x*y for x,y in zip(r,c)),_c(0)) for c in zip(*o.a)] for r in s.a])
    __matmul__=__mul__
    def __rmul__(s,o):return s*o
    def __truediv__(s,o):return s*(1/_c(o))
    def __pow__(s,k):
        r=eye(s.rows)
        for _ in range(k):r=r*s
        return r
    def __eq__(s,o):return isinstance(o,Matrix) and s.shape==o.shape and all(x==y for x,y in zip(s,o))
    @property
    def T(s):return Matrix([list(c) for c in zip(*s.a)])
    def transpose(s):return s.T
    def applyfunc(s,f):return Matrix([[f(x) for x in r] for r in s.a])
    def _el(s,B):
        n=s.rows;A=[[x.q() for x in r]+[x.q() for x in b] for r,b in zip(s.a,B.a)];d=F(1)
        for i in range(n):
            p=next((k for k in range(i,n) if A[k][i]),None)
            if p is None:return F(0),None
            if p!=i:A[i],A[p]=A[p],A[i];d=-d
            v=A[i][i];d*=v;A[i]=[x/v for x in A[i]]
            for k in range(n):
                if k!=i and A[k][i]:c=A[k][i];A[k]=[x-c*y if y else x for x,y in zip(A[k],A[i])]
        return d,Matrix([r[n:] for r in A])
    def inv(s):
        d,X=s._el(eye(s.rows))
        if X is None:raise ValueError('Matrix det == 0; not invertible.')
        return X
    def solve(s,b):return s._el(b)[1]
    LUsolve=solve
    def det(s):
        if all(x.num() for x in s):return _c(s._el(zeros(s.rows,1))[0])
        if s.rows==1:return s.a[0][0]
        return sum(((-1)**j*s.a[0][j]*Matrix([r[:j]+r[j+1:] for r in s.a[1:]]).det() for j in range(s.cols)),_c(0))
    def charpoly(s,x):return (eye(s.rows)*x-s).det()
    def tolist(s):return s.a
    @staticmethod
    def hstack(*m):return Matrix([sum((k.a[i] for k in m),[]) for i in range(m[0].rows)])
def eye(n):return Matrix(n,n,lambda i,j:int(i==j))
def zeros(n,m=None):return Matrix(n,n if m is None else m,lambda i,j:0)
def ones(n,m=None):return Matrix(n,n if m is None else m,lambda i,j:1)
def diag(*a):return Matrix(len(a),len(a),lambda i,j:a[i] if i==j else 0)
