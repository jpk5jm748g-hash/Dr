import warnings;warnings.filterwarnings('ignore')
from bb2 import *
from fast import cell
_c={}
def _PB(d,P):
    if id(P) not in _c:_c[id(P)]=P@np.kron(net(d)[1]-net(d)[0],I3)
    return _c[id(P)]
def width(d,P,c):
    PB=_PB(d,P);return np.array([np.linalg.norm(PB[:,3*j:3*j+3]@(H(d,j,c[j][1])-H(d,j,c[j][0])),2) for j in range(d['N'])])
def cut(d,c,j):
    L=d['L'][j];m=.5*sum(c[j]);m=L if c[j][0]+1e-3<L<c[j][1]-1e-3 else m
    a=[list(b) for b in c];b=[list(q) for q in c];a[j][1]=m;b[j][0]=m;return a,b
def ev(d,P,c):
    try:r=cell(d,c,P)
    except np.linalg.LinAlgError:return 1e-5,None   # no bound: the cell stays open and is split
    t=r[0]
    if t!=t:return 1e-5,None
    return t,((c,t)+tuple(r[1:5]) if t<0 else None)
def step(d,P,n):
    c,e,key=n;w=width(d,P,c);best=None
    for j in np.argsort(w)[::-1]:
        if w[j]<.12*w.max():break
        ch=cut(d,c,j);v=[ev(d,P,x) for x in ch];sc=(max(v[0][0],0)+max(v[1][0],0))-1e-4*sum(q[0]<0 for q in v)
        if best is None or sc<best[0]:best=(sc,ch,v)
        if all(q[0]<0 for q in v):break
    return e,key,[(x,q) for x,q in zip(best[1],best[2])]
