"""Private R25 independent exact graph rebuild and optional ngspice comparison."""
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
import hashlib,math,sys,subprocess
n=1344;f0=100000.;w0=2*math.pi*f0
H=defaultdict(int)
def ix(z,x,a,y,b):return z*224+(2*x+a)*14+2*y+b
def add(i,j,h):
    assert i!=j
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
assert len(parts)==18456
for ext,inner,sgn in [([2688,2689],[0,n],1),([2690,2691],[224,n+224],-1)]:
    p,q=ext;u,v=inner;bs={i:F(0) for i in ext+inner}
    for i,j,b in [(p,q,-F(1,50)),(u,v,-F(1,4)),(p,v,F(1,10)),(q,u,F(1,10))]:
        b*=sgn;bs[i]+=b;bs[j]+=b;parts.append(('L' if b>0 else 'C',i,j,8*abs(b)))
    for i,b in bs.items():parts.append(('C' if b>0 else 'L',i,-1,8*abs(b)))
assert len(parts)==18472 and all(a>0 for k,i,j,a in parts)
canon=sorted((k,min(i,j) if j>=0 else i,max(i,j) if j>=0 else -1,str(a)) for k,i,j,a in parts)
hashval=hashlib.sha256(''.join(f'{k},{i},{j},{a}\n' for k,i,j,a in canon).encode()).hexdigest()
assert hashval=='29465a1c63e0fdcf75c5b673e272263da002d472f8245df95341cb93814af96d',hashval
out=Path('r25_private_results');out.mkdir(exist_ok=True)
s=['Private R25 full Q500 2692-node network','Vsrc src 0 AC 1']
for p in range(2688,2692):s.append(f'Rport{p} '+('src' if p==2688 else '0')+f' n{p+1} 50')
for idx,(k,i,j,a) in enumerate(parts):
    a=float(a);v=a/(8*w0) if k=='C' else 8/(w0*a)
    s.extend([f'Rs{idx} n{i+1} m{idx} {8/a/500:.17g}',f'{k}{idx} m{idx} '+('0' if j<0 else f'n{j+1}')+f' {v:.17g}'])
s+=['.control','set wr_singlescale','ac lin 1 100k 100k','wrdata out.dat v(n2689) v(n2690) v(n2691) v(n2692)','quit','.endc','.end']
(out/'r25_full.cir').write_text('\n'.join(s)+'\n');print('canonical graph PASS',hashval,'branches',len(parts))
if '--spice' in sys.argv:
    r=subprocess.run(['ngspice','-b','r25_full.cir'],cwd=out,capture_output=True,text=True,timeout=300);print(r.stdout,r.stderr);r.check_returncode()
    a=[float(x) for x in (out/'out.dat').read_text().split()];assert len(a)==9
    S21=2*complex(a[5],a[6]);err=abs(S21-complex(.9359440552746385,-.000136980657489283));print('S21',S21,'power',abs(S21)**2,'discrepancy',err);assert err<2e-6
