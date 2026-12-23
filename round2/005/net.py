# exact reconstruction (from user's repo R25/rebuild.py) without file writes
from fractions import Fraction as F
from collections import defaultdict
import hashlib
def build():
    n=1344;H=defaultdict(int)
    def ix(z,x,a,y,b):return z*224+(2*x+a)*14+2*y+b
    def add(i,j,h):
        H[min(i,j),max(i,j)]+=h
    for z in range(6):
     for x in range(8):
      for y in range(7):
       for a in range(2):
        for b in range(2):
         i=ix(z,x,a,y,b);j=ix((z+1)%6,x,a,y,b)
         for o in (0,n):
          if a==0:add(i+o,ix(z,x,1,y,b)+o,4)
          if a==1 and x<7:add(i+o,ix(z,x+1,0,y,b)+o,4)
          if b==0:add(i+o,ix(z,x,a,y,1)+o,4*(-1)**a)
          if b==1 and y<6:add(i+o,ix(z,x,a,y+1,0)+o,4*(-1)**a)
          add(i+o,ix((z+1)%6,x,1-a,y,b)+o,-1)
          add(i+o,ix((z+1)%6,x,a,y,1-b)+o,-(-1)**a)
         add(i,j+n,(-1)**(a+b));add(j,i+n,-(-1)**(a+b))
    parts=[];cs=[F(0)]*(2*n);ks=[F(0)]*(2*n)
    for (i,j),h in sorted(H.items()):
        if not h:continue
        k='C' if h<0 else 'L';a=F(abs(h),4);parts.append((k,i,j,a));s=cs if k=='C' else ks;s[i]+=a;s[j]+=a
    for i in range(2*n):parts.extend([('C',i,-1,6-cs[i]),('L',i,-1,6-ks[i])])
    for ext,inner,sgn in [([2688,2689],[0,n],1),([2690,2691],[224,n+224],-1)]:
        p,q=ext;u,v=inner;bs={i:F(0) for i in ext+inner}
        for i,j,b in [(p,q,-F(1,50)),(u,v,-F(1,4)),(p,v,F(1,10)),(q,u,F(1,10))]:
            b*=sgn;bs[i]+=b;bs[j]+=b;parts.append(('L' if b>0 else 'C',i,j,8*abs(b)))
        for i,b in bs.items():parts.append(('C' if b>0 else 'L',i,-1,8*abs(b)))
    assert len(parts)==18472 and all(a>0 for k,i,j,a in parts)
    canon=sorted((k,min(i,j) if j>=0 else i,max(i,j) if j>=0 else -1,str(a)) for k,i,j,a in parts)
    hv=hashlib.sha256(''.join(f'{k},{i},{j},{a}\n' for k,i,j,a in canon).encode()).hexdigest()
    assert hv=='29465a1c63e0fdcf75c5b673e272263da002d472f8245df95341cb93814af96d'
    return parts
def dist(i):
    if i>=2688: return -1
    r=(i%1344)%224; return (r//14)//2+(r%14)//2
def bdist(i,j):
    return dist(i) if j<0 else min(dist(i),dist(j))
